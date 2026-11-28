// dynamic_newmark_ce_3d.hpp — CE 约束方程精确缩聚的 Newmark 动力时程（opt-in）
//
// 与 dynamic_newmark_3d.hpp 完全解耦：本文件是独立新模块，include 既有头，
// 不修改任何既有求解器 / 选项 / CLI。只有显式调用 solveNewmarkDynamic3D_CE
// 的模型（含 *CE 段）才进入本路径，其余算例逐位不变。
//
// 背景：ANSYS 的 AOD 惯容放大机构用 CE 把辅助自由度绑到主自由度上
//   CE,next,0,2,Ux,alpha,4,UY,-1   →   UY(4) = alpha*UX(2)
// 辅助质量 m2 的真实动能 0.5*m2*(alpha*v)^2 折算到端口就是惯容 b=alpha^2*m2。
// 本模块在 FEM-Eigen 里用同样的约束方程复现这一机构，并输出内部状态
// （u2=alpha*u1、a2、F2=m2*a2），使"端口等效 ≠ 内部物理等效"可在程序内验证。
//
// 力学：CE 语义 Σ coef_i·u_i = constant（与 fem_3d.hpp 静力 CE / ANSYS CE 一致）。
//   选 terms 中最后一个有效非零系数自由度 d 作从属，写成
//     u_d = Σ alpha_p·u_p + c_d,  alpha_p = -coef_p/coef_d, c_d = constant/coef_d
//   构造变换 u = T·q + c（q = 非约束、非从属的独立自由度），在 q 空间跑 Newmark：
//     M_r = TᵀMT,  K_r(u)=TᵀK(u)T,  C_r=TᵀCT,  F_r=TᵀF
//   从属自由度上的真实 m2 自动以 alpha^2*m2 出现在端口。无罚参数、无伪高频、
//   精度机器级；alpha=2/4/8 端口时程应与原生 INERTER / 等效质量逐点一致。
//
// 限制：多 CE 须互不嵌套（一个 CE 的从属自由度不得是另一个 CE 的主自由度）；
//   从属自由度不得是刚性约束自由度。违反时显式抛错，不静默给错结果。
#pragma once

#include "dynamic_newmark_3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {

// ---- S6/S7/S8 共用的纯函数 helper（消除三份 lambdaAt / 约束解析复制）----

// 荷载时程因子 λ(t)：forceFreq>0 时优先取 sin(2π·forceFreq·t)（变速比 CE 对齐
// ANSYS TRANS），否则按 opt.loadType（与 dynamic_newmark_3d.hpp 同语义）。
inline double newmarkLambdaAt(const NewmarkOptions3D& opt, double forceFreq,
                              double t) {
    constexpr double pi = 3.14159265358979323846;
    if (forceFreq > 0.0) return std::sin(2.0 * pi * forceFreq * t);
    const double T = opt.tEnd;
    if (opt.loadType == 1) return std::min(1.0, std::max(0.0, t / T));
    if (opt.loadType == 2)
        return (t >= 0.0 && t <= T) ? std::sin(pi * t / T) : 0.0;
    if (opt.loadType == 3) {
        const int nc = (opt.sineCycles > 0) ? opt.sineCycles : 1;
        return (t >= 0.0 && t <= T) ? std::sin(2.0 * pi * nc * t / T) : 0.0;
    }
    return (t > 0.0) ? 1.0 : 0.0;
}

// 弹性支承（接地弹簧）快照：全局自由度下标 + 刚度 + 预载位移。
struct GroundSpring3D { int dof = 0; double k = 0.0, val = 0.0; };

// 把 m.constraints 拆成刚性约束（cdofs/cvals）与弹性支承（springs）。
inline void collectConstraints3D(const Model3D& m, const DofMap3D& dm,
                                 std::vector<int>& cdofs,
                                 std::vector<double>& cvals,
                                 std::vector<GroundSpring3D>& springs) {
    cdofs.clear(); cvals.clear(); springs.clear();
    for (const auto& c : m.constraints) {
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        if (c.k > 0.0) { springs.push_back({d, c.k, c.value}); continue; }
        auto it = std::find(cdofs.begin(), cdofs.end(), d);
        if (it == cdofs.end()) { cdofs.push_back(d); cvals.push_back(c.value); }
        else cvals[std::distance(cdofs.begin(), it)] = c.value;
    }
}

// CE 缩聚变换：u = T q + c（nd 个全局自由度 → nq 个独立自由度）
struct CeReduction3D {
    bool active = false;
    int nd = 0, nq = 0;
    Eigen::MatrixXd T;              // nd × nq
    Eigen::VectorXd c;              // nd
    std::vector<int> qDofs;         // q[j] 对应的原全局自由度
    std::vector<int> slaveDofs;     // 每个 CE 的从属自由度
};

// 由 m.ces 构造缩聚变换。m.ces 空时返回 active=false（不进入本路径）。
inline CeReduction3D buildCeReduction3D(const Model3D& m, const DofMap3D& dm,
                                        const std::vector<int>& cdofs,
                                        const std::vector<double>& cvals) {
    CeReduction3D R;
    R.nd = dm.nDofs;
    if (m.ces.empty()) return R;

    const int nd = R.nd;
    std::vector<int> ci(nd, -1);
    for (size_t i = 0; i < cdofs.size(); ++i)
        if (cdofs[i] >= 0 && cdofs[i] < nd) ci[cdofs[i]] = static_cast<int>(i);

    // 每个 CE 选最后一个有效、非约束、非零系数的项作为从属自由度。
    std::vector<int> slaveOf(nd, -1);
    std::vector<int> slaveTerm;
    for (size_t k = 0; k < m.ces.size(); ++k) {
        const auto& ce = m.ces[k];
        int d = -1, ti = -1;
        for (int i = static_cast<int>(ce.terms.size()) - 1; i >= 0; --i) {
            const auto& tm = ce.terms[i];
            if (tm.coef == 0.0) continue;
            const int dd = dm.safeDof(tm.node, tm.dof - 1);
            if (dd < 0 || ci[dd] >= 0) continue;
            d = dd; ti = i; break;
        }
        if (d < 0)
            throw std::runtime_error("CE " + std::to_string(ce.id) + " 无可用从属自由度");
        if (slaveOf[d] >= 0)
            throw std::runtime_error("多个 CE 争用同一从属自由度");
        slaveOf[d] = static_cast<int>(k);
        slaveTerm.push_back(ti);
        R.slaveDofs.push_back(d);
    }

    for (int i = 0; i < nd; ++i)
        if (ci[i] < 0 && slaveOf[i] < 0) R.qDofs.push_back(i);
    R.nq = static_cast<int>(R.qDofs.size());
    std::vector<int> qi(nd, -1);
    for (int j = 0; j < R.nq; ++j) qi[R.qDofs[j]] = j;

    R.T = Eigen::MatrixXd::Zero(nd, R.nq);
    R.c = Eigen::VectorXd::Zero(nd);
    for (size_t i = 0; i < cdofs.size(); ++i)
        if (cdofs[i] >= 0 && cdofs[i] < nd) R.c(cdofs[i]) = cvals[i];
    for (int j = 0; j < R.nq; ++j) R.T(R.qDofs[j], j) = 1.0;

    for (size_t k = 0; k < m.ces.size(); ++k) {
        const auto& ce = m.ces[k];
        const int d = R.slaveDofs[k];
        const double cd = ce.terms[slaveTerm[k]].coef;
        R.c(d) = ce.constant / cd;
        for (size_t i = 0; i < ce.terms.size(); ++i) {
            if (static_cast<int>(i) == slaveTerm[k] || ce.terms[i].coef == 0.0) continue;
            const int dd = dm.safeDof(ce.terms[i].node, ce.terms[i].dof - 1);
            if (dd < 0) continue;
            const double alpha = -ce.terms[i].coef / cd;
            if (qi[dd] >= 0) R.T(d, qi[dd]) += alpha;
            else if (ci[dd] >= 0) R.c(d) += alpha * cvals[ci[dd]];
            else throw std::runtime_error("CE 嵌套从属自由度暂不支持");
        }
    }
    R.active = true;
    return R;
}

// CE 机构内部状态快照（展开到全空间，供探针输出 u2/v2/a2 与 F2=m2*a2）
struct CeState3D {
    Eigen::VectorXd u, v, a;
};

// CE 精确缩聚 Newmark 求解。接口与 solveNewmarkDynamic3D 一致；
// stateTrace 非空时逐步记录全空间 u/v/a（opt-in，默认 nullptr 零开销）。
inline NewmarkResult3D solveNewmarkDynamic3D_CE(
    const Model3D& m, const NewmarkOptions3D& opt,
    std::vector<CeState3D>* stateTrace = nullptr) {
    NewmarkResult3D out;
    if (!(opt.dt > 0.0)) { out.error = "invalid_dt"; return out; }
    if (!(opt.tEnd > 0.0)) { out.error = "invalid_tend"; return out; }
    if (!(opt.beta > 0.0)) { out.error = "invalid_beta"; return out; }
    if (!(opt.gamma > 0.0)) { out.error = "invalid_gamma"; return out; }

    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;
    if (nd <= 0) { out.error = "empty_dof_map"; return out; }

    // ---- 单元数据（与既有 Newmark 同源）----
    std::vector<CRElemData> eds;
    eds.reserve(m.elements.size());
    for (const auto& e : m.elements) {
        if (isDiscrete3D(e)) continue;
        if (!m.nodes.count(e.n1) || !m.nodes.count(e.n2))
            throw std::runtime_error("动力单元 " + std::to_string(e.id) + " 引用不存在节点");
        eds.push_back(crMakeElemData(m, e, dm));
    }

    // ---- 约束 / 弹性支承 ----
    std::vector<int> cdofs;
    std::vector<double> cvals;
    std::vector<GroundSpring3D> springs;
    collectConstraints3D(m, dm, cdofs, cvals, springs);

    // ---- CE 缩聚变换 ----
    const CeReduction3D R = buildCeReduction3D(m, dm, cdofs, cvals);
    const int nq = R.nq;
    if (nq <= 0) { out.error = "ce_empty_reduction"; return out; }

    // ---- 参考荷载 Fref（缩聚到 q 空间）----
    Eigen::VectorXd FrefFull = Eigen::VectorXd::Zero(nd);
    for (const auto& ld : m.loads) {
        const int d = dm.safeDof(std::get<0>(ld), std::get<1>(ld) - 1);
        if (d >= 0) FrefFull(d) += std::get<2>(ld);
    }
    for (const auto& s : springs) FrefFull(s.dof) += s.k * s.val;
    for (const auto& e : m.elements) {
        if (e.type != "CABLE" || e.w <= 0.0) continue;
        const double Lc = (e.L0 > 0.0) ? e.L0
                                       : (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
        const double half = -0.5 * e.w * Lc;
        const int d1 = dm.safeDof(e.n1, 2), d2 = dm.safeDof(e.n2, 2);
        if (d1 >= 0) FrefFull(d1) += half;
        if (d2 >= 0) FrefFull(d2) += half;
    }
    const Eigen::VectorXd Fref = R.T.transpose() * FrefFull;
    const double Fnorm = Fref.norm();
    if (!(Fnorm > 0.0)) { out.error = "zero_reference_load"; return out; }

    // ---- 质量矩阵：TᵀMT ----
    const Eigen::MatrixXd M =
        R.T.transpose() * denseMassMatrix3D(m, dm, opt.massMode) * R.T;
    double trace = 0.0;
    for (int i = 0; i < nq; ++i) trace += M(i, i);
    out.massTotal = trace / 3.0;
    if (!(trace > 0.0)) { out.error = "zero_mass_matrix"; return out; }
    if (opt.massMode == 1) {
        for (const auto& e : m.elements)
            if (e.type == "INERTER") {
                out.error = "inerter_requires_consistent_mass";
                return out;
            }
    }

    // ---- 阻尼矩阵：TᵀCT（DAMP 单元 + Rayleigh 在步内叠加）----
    const SparseMat3D Cs = assembleDampingMatrix3D(m, dm);
    Eigen::MatrixXd CdampFull = Eigen::MatrixXd::Zero(nd, nd);
    for (int k = 0; k < Cs.outerSize(); ++k)
        for (SparseMat3D::InnerIterator it(Cs, k); it; ++it)
            CdampFull(it.row(), it.col()) += it.value();
    const Eigen::MatrixXd Cdamp = R.T.transpose() * CdampFull * R.T;

    // ---- 全空间 Fint / Kt（复用 CR 单元一致切线 + 离散弹簧）----
    auto assembleFull = [&](const Eigen::VectorXd& uu, Eigen::VectorXd& Fint,
                            Eigen::MatrixXd& Kt) {
        Fint = Eigen::VectorXd::Zero(nd);
        Kt = Eigen::MatrixXd::Zero(nd, nd);
        Eigen::Matrix<double, 14, 1> ue, fe;
        Eigen::Matrix<double, 14, 14> Ke;
        for (const auto& ed : eds) {
            if (opt.strainMeasure == 1 && ed.n == 6 && ed.type == "TRUSS") {
                const Vec3 u1(uu(ed.gdofs[0]), uu(ed.gdofs[1]), uu(ed.gdofs[2]));
                const Vec3 u2(uu(ed.gdofs[3]), uu(ed.gdofs[4]), uu(ed.gdofs[5]));
                const Vec3 lv = (ed.p2 + u2) - (ed.p1 + u1);
                const double Ln = std::max(lv.norm(), 1.0e-12);
                const Vec3 c = lv / Ln;
                const double EA = ed.Eeff * ed.A;
                const double N = EA * std::log(Ln / ed.L0) - EA * ed.istrnEff;
                const Eigen::Matrix3d Gm =
                    (EA / Ln) * (c * c.transpose())
                    + (N / Ln) * (Eigen::Matrix3d::Identity() - c * c.transpose());
                Eigen::Matrix<double, 6, 6> K6;
                K6.block<3, 3>(0, 0) = Gm;  K6.block<3, 3>(0, 3) = -Gm;
                K6.block<3, 3>(3, 0) = -Gm; K6.block<3, 3>(3, 3) = Gm;
                const Vec3 f1 = -N * c, f2 = N * c;
                for (int k = 0; k < 3; ++k) {
                    Fint(ed.gdofs[k]) += f1[k];
                    Fint(ed.gdofs[3 + k]) += f2[k];
                }
                for (int r = 0; r < 6; ++r)
                    for (int cc = 0; cc < 6; ++cc)
                        Kt(ed.gdofs[r], ed.gdofs[cc]) += K6(r, cc);
                continue;
            }
            ue.setZero();
            for (int k = 0; k < ed.n; ++k) ue[k] = uu(ed.gdofs[k]);
            crElementInternal(ed, ue, fe, true, &Ke);
            for (int k = 0; k < ed.n; ++k) Fint(ed.gdofs[k]) += fe[k];
            for (int r = 0; r < ed.n; ++r)
                for (int c = 0; c < ed.n; ++c)
                    Kt(ed.gdofs[r], ed.gdofs[c]) += Ke(r, c);
        }
        for (const auto& s : springs) {
            Fint(s.dof) += s.k * uu(s.dof);
            Kt(s.dof, s.dof) += s.k;
        }
        for (const auto& e : m.elements) {
            if (e.type != "SPRING") continue;
            const std::vector<int> g = elementGdofs3D(dm, e);
            const double k = e.springK;
            const double du = uu(g[1]) - uu(g[0]);
            Fint(g[0]) -= k * du;
            Fint(g[1]) += k * du;
            Kt(g[0], g[0]) += k;
            Kt(g[1], g[1]) += k;
            Kt(g[0], g[1]) -= k;
            Kt(g[1], g[0]) -= k;
        }
    };

    // 缩聚空间的 Fint / Kt：u = Tq + c
    auto assemble = [&](const Eigen::VectorXd& q, Eigen::VectorXd& Fr,
                        Eigen::MatrixXd& Kr) {
        const Eigen::VectorXd uu = R.T * q + R.c;
        Eigen::VectorXd Fint;
        Eigen::MatrixXd Kt;
        assembleFull(uu, Fint, Kt);
        Fr = R.T.transpose() * Fint;
        Kr = R.T.transpose() * Kt * R.T;
    };

    // ---- 控制自由度（可能是从属自由度，用展开后的全空间向量取）----
    const int ctrlFull = dm.safeDof(opt.ctrlNode, opt.ctrlDof - 1);
    if (ctrlFull < 0) { out.error = "invalid_control_dof"; return out; }
    auto ctrlOf = [&](const Eigen::VectorXd& q, const Eigen::VectorXd& qv,
                      const Eigen::VectorXd& qa,
                      double& du, double& dv, double& da) {
        const Eigen::VectorXd uu = R.T * q + R.c;
        const Eigen::VectorXd vv = R.T * qv;
        const Eigen::VectorXd aa = R.T * qa;
        du = uu(ctrlFull); dv = vv(ctrlFull); da = aa(ctrlFull);
    };

    auto lambdaAt = [&](double t) -> double {
        return newmarkLambdaAt(opt, 0.0, t);
    };

    // ---- 初态 ----
    Eigen::VectorXd q = Eigen::VectorXd::Zero(nq);
    Eigen::VectorXd qv = Eigen::VectorXd::Zero(nq);
    Eigen::VectorXd qa = Eigen::VectorXd::Zero(nq);
    Eigen::VectorXd Fint_r, Rvec;
    Eigen::MatrixXd Kt_r;
    assemble(q, Fint_r, Kt_r);
    {
        const double lam0 = lambdaAt(opt.dt);
        Rvec = lam0 * Fref - Fint_r;
        qa = M.ldlt().solve(Rvec);
    }

    const double a0 = 1.0 / (opt.beta * opt.dt * opt.dt);
    const double a1 = opt.gamma / (opt.beta * opt.dt);
    const double a2 = 1.0 / (opt.beta * opt.dt);
    const double a3 = 1.0 / (2.0 * opt.beta) - 1.0;
    const double a4 = 1.0 - opt.gamma / opt.beta;
    const double a5 = opt.dt * (1.0 - opt.gamma / (2.0 * opt.beta));

    double strainE = 0.0, workE = 0.0;
    Eigen::VectorXd FintOld = Fint_r;
    double lamOld = 0.0;

    NewmarkPoint3D p0;
    p0.step = 0; p0.t = 0.0; p0.lambda = 0.0;
    double cu = 0.0, cv = 0.0, ca = 0.0;
    ctrlOf(q, qv, qa, cu, cv, ca);
    p0.ctrlDisp = cu; p0.ctrlVel = 0.0; p0.ctrlAcc = ca;
    p0.kinetic = 0.0; p0.strain = 0.0; p0.externalWork = 0.0;
    p0.converged = true;
    out.points.push_back(p0);
    if (stateTrace) {
        CeState3D s;
        s.u = R.T * q + R.c;
        s.v = R.T * qv;
        s.a = R.T * qa;
        stateTrace->push_back(std::move(s));
    }

    const int nSteps = static_cast<int>(std::ceil(opt.tEnd / opt.dt));
    Eigen::MatrixXd Keff(nq, nq), Cmat(nq, nq), A(nq, nq);
    Eigen::VectorXd b(nq), aNew(nq), vNew(nq), Fext(nq);
    bool allConv = true;

    for (int step = 1; step <= nSteps; ++step) {
        const double t = step * opt.dt;
        const double lam = lambdaAt(t);
        Fext = lam * Fref;

        Cmat = opt.cMass * M + opt.cStiff * Kt_r + Cdamp;
        A.noalias() = a0 * M + a1 * Cmat;

        Eigen::VectorXd qTrial = q + opt.dt * qv
                               + (opt.dt * opt.dt * (0.5 - opt.beta)) * qa;
        bool conv = false;
        int iter = 0;
        double resNorm = 0.0;
        while (iter < opt.maxIter) {
            aNew = a0 * (qTrial - q) - a2 * qv - a3 * qa;
            vNew = a1 * (qTrial - q) + a4 * qv + a5 * qa;
            Eigen::VectorXd FiTrial;
            Eigen::MatrixXd KtTrial;
            assemble(qTrial, FiTrial, KtTrial);
            Rvec = Fext - FiTrial - M * aNew - Cmat * vNew;
            Keff = A + KtTrial;
            b = Rvec;
            resNorm = b.norm();
            const Eigen::VectorXd dq = Keff.ldlt().solve(b);
            qTrial += dq;
            ++iter;
            if (resNorm <= opt.tolForce * Fnorm) { conv = true; break; }
        }
        if (!conv) {
            out.error = "newton_not_converged";
            allConv = false;
            break;
        }

        aNew = a0 * (qTrial - q) - a2 * qv - a3 * qa;
        vNew = a1 * (qTrial - q) + a4 * qv + a5 * qa;
        Eigen::VectorXd FiNew;
        Eigen::MatrixXd KtNew;
        assemble(qTrial, FiNew, KtNew);

        // 能量：TᵀFint 与 q 共轭，故 Fint·du = Fint_r·dq
        strainE += 0.5 * (FiNew + FintOld).dot(qTrial - q);
        workE += 0.5 * (lam + lamOld) * Fref.dot(qTrial - q);

        q = qTrial; qv = vNew; qa = aNew;
        FintOld = FiNew; Kt_r = KtNew; lamOld = lam;

        ctrlOf(q, qv, qa, cu, cv, ca);
        NewmarkPoint3D p;
        p.step = step; p.t = t; p.lambda = lam;
        p.ctrlDisp = cu; p.ctrlVel = cv; p.ctrlAcc = ca;
        p.residual = resNorm; p.iterations = iter;
        p.kinetic = 0.5 * qv.dot(M * qv);
        p.strain = strainE; p.externalWork = workE;
        p.converged = true;
        out.points.push_back(p);
        if (stateTrace) {
            CeState3D s;
            s.u = R.T * q + R.c;
            s.v = R.T * qv;
            s.a = R.T * qa;
            stateTrace->push_back(std::move(s));
        }
    }

    out.steps = static_cast<int>(out.points.size()) - 1;
    out.converged = allConv && out.steps == nSteps;
    const Eigen::VectorXd uFinal = R.T * q + R.c;
    const Eigen::VectorXd vFinal = R.T * qv;
    const Eigen::VectorXd aFinal = R.T * qa;
    out.u.assign(uFinal.data(), uFinal.data() + nd);
    out.v.assign(vFinal.data(), vFinal.data() + nd);
    out.a.assign(aFinal.data(), aFinal.data() + nd);
    return out;
}

// ============================================================================
// S7 opt-in：变速比 CE（AOD-2026 多传动比算例）
// ----------------------------------------------------------------------------
// ANSYS 的 aod-2026 在每个时间步 SOLVE 前用"上一步末"的主位移重算传动比 rm，
// 再更新 CE 系数求解该步（步首冻结、步内固定）。例如 AOD 分段规则：
//   rm=3                       |u|<=0.05
//   rm=3+(|u|-0.05)/0.15*2     0.05<|u|<0.2
//   rm=5                       |u|>=0.2
// 这与固定 α 的 S6 缩聚不同：T 每步随 rm 变化，M_r=TᵀMT、C_r、F_r 同步刷新。
// 状态量取缩聚空间的 q（主自由度），故 u1 连续；从属 u2=rm*q 随 rm 跳变——
// 与 ANSYS 重定义 CE 后的语义一致。
struct CeRatioRule {
    int ceIndex = 0;        // m.ces 下标
    int termIndex = 0;      // 该 CE 中系数随位移变化的项（0-based）
    int masterNode = 0;     // 用哪个节点的位移算 ratio
    int masterDof = 1;      // 该节点的自由度（1~6）
    double base = 1.0;      // 该项系数 = base * ratio(...)（负系数用 base=-1）
    // 折线表 (|u|, ratio)，按 |u| 升序；首尾点即两侧平台，段间线性插值。
    // 例如 AOD-2026 的 rm=3(|u|<=0.05)/线性/5(|u|>=0.2) 即 [(0.05,3),(0.2,5)]。
    // 至少 2 点才有效；空表恒返回 1.0（退化为固定 base）。
    std::vector<std::pair<double, double>> points;
    double ratioAt(double uabs) const {
        if (points.size() < 2) return 1.0;
        if (uabs <= points.front().first) return points.front().second;
        if (uabs >= points.back().first) return points.back().second;
        for (std::size_t i = 1; i < points.size(); ++i) {
            const double x0 = points[i - 1].first, x1 = points[i].first;
            if (uabs <= x1) {
                const double y0 = points[i - 1].second, y1 = points[i].second;
                if (x1 > x0) return y0 + (uabs - x0) / (x1 - x0) * (y1 - y0);
                return y0;   // 退化段（x1<=x0）取左端值
            }
        }
        return points.back().second;
    }
};

// 变速比 CE Newmark 求解。rules 非空才启用刷新；forceFreq>0 时荷载取
// Fref*sin(2π*forceFreq*t)，否则沿用 opt.loadType（与 S6 同）。
// ratioTrace 非空时逐步记录各 rule 的当前 ratio（供与 ANSYS ux.txt 对照）。
inline NewmarkResult3D solveNewmarkDynamic3D_CeVariable(
    const Model3D& m, const NewmarkOptions3D& opt,
    const std::vector<CeRatioRule>& rules,
    std::vector<CeState3D>* stateTrace = nullptr,
    std::vector<double>* ratioTrace = nullptr,
    double forceFreq = 0.0) {
    NewmarkResult3D out;
    if (!(opt.dt > 0.0)) { out.error = "invalid_dt"; return out; }
    if (!(opt.tEnd > 0.0)) { out.error = "invalid_tend"; return out; }
    if (!(opt.beta > 0.0)) { out.error = "invalid_beta"; return out; }
    if (!(opt.gamma > 0.0)) { out.error = "invalid_gamma"; return out; }
    if (rules.empty()) { out.error = "empty_ratio_rules"; return out; }

    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;
    if (nd <= 0) { out.error = "empty_dof_map"; return out; }

    // 工作副本：每步只改 ces 系数，不改质量/刚度/荷载。
    Model3D mw = m;
    for (const auto& r : rules) {
        if (r.ceIndex < 0 || r.ceIndex >= static_cast<int>(mw.ces.size()) ||
            r.termIndex < 0 || r.termIndex >=
                static_cast<int>(mw.ces[r.ceIndex].terms.size())) {
            out.error = "invalid_ratio_rule_index";
            return out;
        }
    }

    std::vector<CRElemData> eds;
    eds.reserve(m.elements.size());
    for (const auto& e : m.elements) {
        if (isDiscrete3D(e)) continue;
        if (!m.nodes.count(e.n1) || !m.nodes.count(e.n2))
            throw std::runtime_error("动力单元 " + std::to_string(e.id) + " 引用不存在节点");
        eds.push_back(crMakeElemData(m, e, dm));
    }

    std::vector<int> cdofs;
    std::vector<double> cvals;
    std::vector<GroundSpring3D> springs;
    collectConstraints3D(m, dm, cdofs, cvals, springs);

    // 不随 CE 变化的全空间量（只算一次）
    Eigen::VectorXd FrefFull = Eigen::VectorXd::Zero(nd);
    for (const auto& ld : m.loads) {
        const int d = dm.safeDof(std::get<0>(ld), std::get<1>(ld) - 1);
        if (d >= 0) FrefFull(d) += std::get<2>(ld);
    }
    for (const auto& s : springs) FrefFull(s.dof) += s.k * s.val;
    for (const auto& e : m.elements) {
        if (e.type != "CABLE" || e.w <= 0.0) continue;
        const double Lc = (e.L0 > 0.0) ? e.L0
                                       : (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
        const double half = -0.5 * e.w * Lc;
        const int d1 = dm.safeDof(e.n1, 2), d2 = dm.safeDof(e.n2, 2);
        if (d1 >= 0) FrefFull(d1) += half;
        if (d2 >= 0) FrefFull(d2) += half;
    }
    const Eigen::MatrixXd Mfull = denseMassMatrix3D(m, dm, opt.massMode);
    const SparseMat3D Cs = assembleDampingMatrix3D(m, dm);
    Eigen::MatrixXd CdampFull = Eigen::MatrixXd::Zero(nd, nd);
    for (int k = 0; k < Cs.outerSize(); ++k)
        for (SparseMat3D::InnerIterator it(Cs, k); it; ++it)
            CdampFull(it.row(), it.col()) += it.value();

    // 随 CE 刷新的缩聚量
    CeReduction3D R;
    Eigen::VectorXd Fref;
    Eigen::MatrixXd M, Cdamp;
    double Fnorm = 0.0;
    int nq = 0;

    // 用当前全空间位移刷新 ratio → CE 系数 → R → M/C/F（步首冻结）
    std::vector<int> masterDofIdx;
    for (const auto& r : rules)
        masterDofIdx.push_back(dm.safeDof(r.masterNode, r.masterDof - 1));

    auto refresh = [&](const Eigen::VectorXd& uFull) -> bool {
        for (std::size_t i = 0; i < rules.size(); ++i) {
            const auto& r = rules[i];
            const double uabs = (masterDofIdx[i] >= 0)
                              ? std::abs(uFull(masterDofIdx[i])) : 0.0;
            const double ratio = r.ratioAt(uabs);
            mw.ces[r.ceIndex].terms[r.termIndex].coef = r.base * ratio;
            if (ratioTrace) ratioTrace->push_back(ratio);
        }
        R = buildCeReduction3D(mw, dm, cdofs, cvals);
        nq = R.nq;
        if (nq <= 0) return false;
        Fref = R.T.transpose() * FrefFull;
        Fnorm = Fref.norm();
        M = R.T.transpose() * Mfull * R.T;
        Cdamp = R.T.transpose() * CdampFull * R.T;
        return Fnorm > 0.0 && M.trace() > 0.0;
    };

    // 初态：u=0 → 各 rule 折线在 u=0 处取值（AOD 即平台段 ratio）
    Eigen::VectorXd q0Full = Eigen::VectorXd::Zero(nd);
    if (!refresh(q0Full)) { out.error = "ce_refresh_failed_initial"; return out; }
    if (opt.massMode == 1) {
        for (const auto& e : m.elements)
            if (e.type == "INERTER") {
                out.error = "inerter_requires_consistent_mass";
                return out;
            }
    }
    double trace = 0.0;
    for (int i = 0; i < nq; ++i) trace += M(i, i);
    out.massTotal = trace / 3.0;

    auto assembleFull = [&](const Eigen::VectorXd& uu, Eigen::VectorXd& Fint,
                            Eigen::MatrixXd& Kt) {
        Fint = Eigen::VectorXd::Zero(nd);
        Kt = Eigen::MatrixXd::Zero(nd, nd);
        Eigen::Matrix<double, 14, 1> ue, fe;
        Eigen::Matrix<double, 14, 14> Ke;
        for (const auto& ed : eds) {
            if (opt.strainMeasure == 1 && ed.n == 6 && ed.type == "TRUSS") {
                const Vec3 u1(uu(ed.gdofs[0]), uu(ed.gdofs[1]), uu(ed.gdofs[2]));
                const Vec3 u2(uu(ed.gdofs[3]), uu(ed.gdofs[4]), uu(ed.gdofs[5]));
                const Vec3 lv = (ed.p2 + u2) - (ed.p1 + u1);
                const double Ln = std::max(lv.norm(), 1.0e-12);
                const Vec3 c = lv / Ln;
                const double EA = ed.Eeff * ed.A;
                const double N = EA * std::log(Ln / ed.L0) - EA * ed.istrnEff;
                const Eigen::Matrix3d Gm =
                    (EA / Ln) * (c * c.transpose())
                    + (N / Ln) * (Eigen::Matrix3d::Identity() - c * c.transpose());
                Eigen::Matrix<double, 6, 6> K6;
                K6.block<3, 3>(0, 0) = Gm;  K6.block<3, 3>(0, 3) = -Gm;
                K6.block<3, 3>(3, 0) = -Gm; K6.block<3, 3>(3, 3) = Gm;
                const Vec3 f1 = -N * c, f2 = N * c;
                for (int k = 0; k < 3; ++k) {
                    Fint(ed.gdofs[k]) += f1[k];
                    Fint(ed.gdofs[3 + k]) += f2[k];
                }
                for (int r = 0; r < 6; ++r)
                    for (int cc = 0; cc < 6; ++cc)
                        Kt(ed.gdofs[r], ed.gdofs[cc]) += K6(r, cc);
                continue;
            }
            ue.setZero();
            for (int k = 0; k < ed.n; ++k) ue[k] = uu(ed.gdofs[k]);
            crElementInternal(ed, ue, fe, true, &Ke);
            for (int k = 0; k < ed.n; ++k) Fint(ed.gdofs[k]) += fe[k];
            for (int r = 0; r < ed.n; ++r)
                for (int c = 0; c < ed.n; ++c)
                    Kt(ed.gdofs[r], ed.gdofs[c]) += Ke(r, c);
        }
        for (const auto& s : springs) {
            Fint(s.dof) += s.k * uu(s.dof);
            Kt(s.dof, s.dof) += s.k;
        }
        for (const auto& e : m.elements) {
            if (e.type != "SPRING") continue;
            const std::vector<int> g = elementGdofs3D(dm, e);
            const double k = e.springK;
            const double du = uu(g[1]) - uu(g[0]);
            Fint(g[0]) -= k * du;
            Fint(g[1]) += k * du;
            Kt(g[0], g[0]) += k;
            Kt(g[1], g[1]) += k;
            Kt(g[0], g[1]) -= k;
            Kt(g[1], g[0]) -= k;
        }
    };

    auto assemble = [&](const Eigen::VectorXd& qq, Eigen::VectorXd& Fr,
                        Eigen::MatrixXd& Kr) {
        const Eigen::VectorXd uu = R.T * qq + R.c;
        Eigen::VectorXd Fint;
        Eigen::MatrixXd Kt;
        assembleFull(uu, Fint, Kt);
        Fr = R.T.transpose() * Fint;
        Kr = R.T.transpose() * Kt * R.T;
    };

    const int ctrlFull = dm.safeDof(opt.ctrlNode, opt.ctrlDof - 1);
    if (ctrlFull < 0) { out.error = "invalid_control_dof"; return out; }
    auto ctrlOf = [&](const Eigen::VectorXd& qq, const Eigen::VectorXd& qv,
                      const Eigen::VectorXd& qa,
                      double& du, double& dv, double& da) {
        du = (R.T * qq + R.c)(ctrlFull);
        dv = (R.T * qv)(ctrlFull);
        da = (R.T * qa)(ctrlFull);
    };

    auto lambdaAt = [&](double t) -> double {
        return newmarkLambdaAt(opt, forceFreq, t);
    };

    Eigen::VectorXd q = Eigen::VectorXd::Zero(nq);
    Eigen::VectorXd qv = Eigen::VectorXd::Zero(nq);
    Eigen::VectorXd qa = Eigen::VectorXd::Zero(nq);
    Eigen::VectorXd Fint_r, Rvec;
    Eigen::MatrixXd Kt_r;
    assemble(q, Fint_r, Kt_r);
    {
        // 正弦激励（forceFreq>0）用 t=0 的荷载算初始加速度，与 ANSYS
        // TRANS 默认初态一致（S5 的 lambdaAt(dt) 口径仅适用于阶跃）。
        const double lam0 = (forceFreq > 0.0) ? lambdaAt(0.0) : lambdaAt(opt.dt);
        Rvec = lam0 * Fref - Fint_r;
        qa = M.ldlt().solve(Rvec);
    }

    const double a0 = 1.0 / (opt.beta * opt.dt * opt.dt);
    const double a1 = opt.gamma / (opt.beta * opt.dt);
    const double a2 = 1.0 / (opt.beta * opt.dt);
    const double a3 = 1.0 / (2.0 * opt.beta) - 1.0;
    const double a4 = 1.0 - opt.gamma / opt.beta;
    const double a5 = opt.dt * (1.0 - opt.gamma / (2.0 * opt.beta));

    double strainE = 0.0, workE = 0.0;
    Eigen::VectorXd FintOld = Fint_r;
    double lamOld = 0.0;

    NewmarkPoint3D p0;
    p0.step = 0; p0.t = 0.0; p0.lambda = 0.0;
    double cu = 0.0, cv = 0.0, ca = 0.0;
    ctrlOf(q, qv, qa, cu, cv, ca);
    p0.ctrlDisp = cu; p0.ctrlVel = 0.0; p0.ctrlAcc = ca;
    p0.converged = true;
    out.points.push_back(p0);
    if (stateTrace) {
        CeState3D s;
        s.u = R.T * q + R.c; s.v = R.T * qv; s.a = R.T * qa;
        stateTrace->push_back(std::move(s));
    }

    const int nSteps = static_cast<int>(std::ceil(opt.tEnd / opt.dt));
    Eigen::MatrixXd Keff, Cmat, A;
    Eigen::VectorXd b, aNew, vNew, Fext;
    bool allConv = true;

    for (int step = 1; step <= nSteps; ++step) {
        const double t = step * opt.dt;
        // 步首：用上一步末的全空间位移刷新变速比与缩聚矩阵
        const Eigen::VectorXd uCur = R.T * q + R.c;
        if (!refresh(uCur)) { out.error = "ce_refresh_failed_step"; allConv = false; break; }
        Eigen::VectorXd FiCur;
        Eigen::MatrixXd KtCur;
        assemble(q, FiCur, KtCur);
        FintOld = FiCur;
        Kt_r = KtCur;

        const double lam = lambdaAt(t);
        Fext = lam * Fref;
        Cmat = opt.cMass * M + opt.cStiff * Kt_r + Cdamp;
        A.noalias() = a0 * M + a1 * Cmat;

        Eigen::VectorXd qTrial = q + opt.dt * qv
                               + (opt.dt * opt.dt * (0.5 - opt.beta)) * qa;
        bool conv = false;
        int iter = 0;
        double resNorm = 0.0;
        while (iter < opt.maxIter) {
            aNew = a0 * (qTrial - q) - a2 * qv - a3 * qa;
            vNew = a1 * (qTrial - q) + a4 * qv + a5 * qa;
            Eigen::VectorXd FiTrial;
            Eigen::MatrixXd KtTrial;
            assemble(qTrial, FiTrial, KtTrial);
            Rvec = Fext - FiTrial - M * aNew - Cmat * vNew;
            Keff = A + KtTrial;
            b = Rvec;
            resNorm = b.norm();
            const Eigen::VectorXd dq = Keff.ldlt().solve(b);
            qTrial += dq;
            ++iter;
            if (resNorm <= opt.tolForce * Fnorm) { conv = true; break; }
        }
        if (!conv) { out.error = "newton_not_converged"; allConv = false; break; }

        aNew = a0 * (qTrial - q) - a2 * qv - a3 * qa;
        vNew = a1 * (qTrial - q) + a4 * qv + a5 * qa;
        Eigen::VectorXd FiNew;
        Eigen::MatrixXd KtNew;
        assemble(qTrial, FiNew, KtNew);
        strainE += 0.5 * (FiNew + FintOld).dot(qTrial - q);
        workE += 0.5 * (lam + lamOld) * Fref.dot(qTrial - q);

        q = qTrial; qv = vNew; qa = aNew;
        FintOld = FiNew; Kt_r = KtNew; lamOld = lam;

        ctrlOf(q, qv, qa, cu, cv, ca);
        NewmarkPoint3D p;
        p.step = step; p.t = t; p.lambda = lam;
        p.ctrlDisp = cu; p.ctrlVel = cv; p.ctrlAcc = ca;
        p.residual = resNorm; p.iterations = iter;
        p.kinetic = 0.5 * qv.dot(M * qv);
        p.strain = strainE; p.externalWork = workE;
        p.converged = true;
        out.points.push_back(p);
        if (stateTrace) {
            CeState3D s;
            s.u = R.T * q + R.c; s.v = R.T * qv; s.a = R.T * qa;
            stateTrace->push_back(std::move(s));
        }
    }

    out.steps = static_cast<int>(out.points.size()) - 1;
    out.converged = allConv && out.steps == nSteps;
    const Eigen::VectorXd uFinal = R.T * q + R.c;
    const Eigen::VectorXd vFinal = R.T * qv;
    const Eigen::VectorXd aFinal = R.T * qa;
    out.u.assign(uFinal.data(), uFinal.data() + nd);
    out.v.assign(vFinal.data(), vFinal.data() + nd);
    out.a.assign(aFinal.data(), aFinal.data() + nd);
    return out;
}

// ============================================================================
// S8 opt-in：全自由度 + Lagrange 乘子 + 纯 Newmark（带数值耗散）的变速比 CE
// （逐位对齐 ANSYS TRANS 的从属自由度速度历史与数值耗散）
// ----------------------------------------------------------------------------
// 背景：S7 用"缩聚"（消去从属自由度）实现变速比，位移与 ANSYS 差 44%。
// 根因有二：
//   1) ANSYS 保留从属自由度作为独立 Newmark 状态（其速度含 ṙm·u 历史项），
//      而缩聚强制 v_slave=rm·v_main，丢掉该历史项；
//   2) ANSYS TRANS 默认积分（日志 "USING NEWMARK ALGORITHM"）为纯 Newmark
//      β=0.25250625、γ=0.505（满足 β=(γ+1/2)^2/4，γ>1/2 引入轻微数值耗散），
//      而非平均加速度 β=1/4、γ=1/2；β 须取精确值，5 位小数会累积 ~10% 漂移。
// 本模块：全自由度状态 + CE 用 Lagrange 乘子每步硬约束（G·u=c，仅约束位移，
//   速度/加速度由全系统 Newmark 递推自由演化，故保留 ṙm·u 项），复现 ANSYS
//   位移时程与内部状态。实测 aod-2026 全 120 步逐点差 ~5e-11 m（机器精度）。
//
// 限制：本求解器面向"线性离散单元"（SPRING/MASS/DAMP/INERTER + 弹性支承）的
//   变速比机构（AOD 类），不做 CR 梁/桁架的几何非线性（该场景请用 S6/S7）。
//   纯 opt-in：只有显式调用本函数才进入，既有 S5/S6/S7 路径逐位不变。
//
// 纯 Newmark 离散形式（hhtAlpha=0；保留参数以兼容潜在 HHT 扩展）：
//   u_{n+1}=u_n+Δt·v_n+Δt²[(1/2−β)a_n+β·a_{n+1}]
//   v_{n+1}=v_n+Δt[(1−γ)a_n+γ·a_{n+1}]
//   M·a_{n+1} + (1+α)[C·v_{n+1}+K·u_{n+1}] − α[C·v_n+K·u_n] + Gᵀλ = F
//   G·u_{n+1} = c     （α=0 即纯 Newmark；α≠0 为 HHT 平衡偏移）
inline NewmarkResult3D solveNewmarkDynamic3D_CeVariableLagrange(
    const Model3D& m, const NewmarkOptions3D& opt,
    const std::vector<CeRatioRule>& rules,
    std::vector<CeState3D>* stateTrace = nullptr,
    std::vector<double>* ratioTrace = nullptr,
    double forceFreq = 0.0,
    double hhtAlpha = 0.0) {
    NewmarkResult3D out;
    if (!(opt.dt > 0.0)) { out.error = "invalid_dt"; return out; }
    if (!(opt.tEnd > 0.0)) { out.error = "invalid_tend"; return out; }
    if (!(opt.beta > 0.0)) { out.error = "invalid_beta"; return out; }
    if (!(opt.gamma > 0.0)) { out.error = "invalid_gamma"; return out; }
    if (rules.empty()) { out.error = "empty_ratio_rules"; return out; }

    // 本求解器只装配 SPRING/MASS/DAMP/INERTER + 弹性支承的线性 K/M/C；
    // 含梁/桁架/索等单元会静默丢刚度，显式拒绝而非给错结果。
    for (const auto& e : m.elements) {
        if (!isDiscrete3D(e)) {
            out.error = "unsupported_element_for_full_solver";
            return out;
        }
    }

    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;
    if (nd <= 0) { out.error = "empty_dof_map"; return out; }

    // 工作副本：每步只改 ces 系数。
    Model3D mw = m;
    for (const auto& r : rules) {
        if (r.ceIndex < 0 || r.ceIndex >= static_cast<int>(mw.ces.size()) ||
            r.termIndex < 0 || r.termIndex >=
                static_cast<int>(mw.ces[r.ceIndex].terms.size())) {
            out.error = "invalid_ratio_rule_index";
            return out;
        }
    }

    // ---- 刚性约束 / 弹性支承 ----
    std::vector<int> cdofs;
    std::vector<double> cvals;
    std::vector<GroundSpring3D> springs;
    collectConstraints3D(m, dm, cdofs, cvals, springs);
    std::vector<double> cvalByDof(nd, 0.0);
    for (std::size_t i = 0; i < cdofs.size(); ++i) cvalByDof[cdofs[i]] = cvals[i];

    // ---- 自由自由度映射 ----
    std::vector<int> freeDofs;
    std::vector<int> fidx(nd, -1);
    for (int i = 0; i < nd; ++i) {
        if (std::find(cdofs.begin(), cdofs.end(), i) == cdofs.end()) {
            fidx[i] = static_cast<int>(freeDofs.size());
            freeDofs.push_back(i);
        }
    }
    const int nf = static_cast<int>(freeDofs.size());
    if (nf <= 0) { out.error = "ce_empty_free_dofs"; return out; }
    const int nce = static_cast<int>(mw.ces.size());
    if (nce <= 0) { out.error = "empty_ces"; return out; }

    // ---- 自由空间常量矩阵（线性离散单元，K/C/M 恒定）----
    const Eigen::MatrixXd Mfull = denseMassMatrix3D(m, dm, opt.massMode);
    const SparseMat3D Cs = assembleDampingMatrix3D(m, dm);
    Eigen::MatrixXd CdampFull = Eigen::MatrixXd::Zero(nd, nd);
    for (int k = 0; k < Cs.outerSize(); ++k)
        for (SparseMat3D::InnerIterator it(Cs, k); it; ++it)
            CdampFull(it.row(), it.col()) += it.value();
    // 线性刚度：SPRING 单元 + 弹性支承，在 u=0 装配一次。
    Eigen::MatrixXd Kfull = Eigen::MatrixXd::Zero(nd, nd);
    for (const auto& s : springs) Kfull(s.dof, s.dof) += s.k;
    for (const auto& e : m.elements) {
        if (e.type != "SPRING") continue;
        const std::vector<int> g = elementGdofs3D(dm, e);
        const double k = e.springK;
        Kfull(g[0], g[0]) += k; Kfull(g[1], g[1]) += k;
        Kfull(g[0], g[1]) -= k; Kfull(g[1], g[0]) -= k;
    }

    auto slice = [&](const Eigen::MatrixXd& A) {
        Eigen::MatrixXd B(nf, nf);
        for (int i = 0; i < nf; ++i)
            for (int j = 0; j < nf; ++j)
                B(i, j) = A(freeDofs[i], freeDofs[j]);
        return B;
    };
    const Eigen::MatrixXd M = slice(Mfull);
    const Eigen::MatrixXd Cdamp = slice(CdampFull);
    const Eigen::MatrixXd K = slice(Kfull);
    const Eigen::MatrixXd C = opt.cMass * M + opt.cStiff * K + Cdamp;
    double trace = 0.0;
    for (int i = 0; i < nf; ++i) trace += M(i, i);
    out.massTotal = trace / 3.0;
    if (!(trace > 0.0)) { out.error = "zero_mass_matrix"; return out; }
    if (opt.massMode == 1) {
        for (const auto& e : m.elements)
            if (e.type == "INERTER") {
                out.error = "inerter_requires_consistent_mass";
                return out;
            }
    }

    // ---- 参考荷载（自由空间）----
    Eigen::VectorXd FrefFull = Eigen::VectorXd::Zero(nd);
    for (const auto& ld : m.loads) {
        const int d = dm.safeDof(std::get<0>(ld), std::get<1>(ld) - 1);
        if (d >= 0) FrefFull(d) += std::get<2>(ld);
    }
    for (const auto& s : springs) FrefFull(s.dof) += s.k * s.val;
    Eigen::VectorXd Fref(nf);
    for (int j = 0; j < nf; ++j) Fref(j) = FrefFull(freeDofs[j]);
    const double Fnorm = Fref.norm();
    if (!(Fnorm > 0.0)) { out.error = "zero_reference_load"; return out; }

    // ---- 主自由度（算 ratio）在自由空间的下标 ----
    std::vector<int> masterFreeIdx;
    for (const auto& r : rules)
        masterFreeIdx.push_back(fidx[dm.safeDof(r.masterNode, r.masterDof - 1)]);

    // ---- 由 mw.ces 构造 G(nce×nf) 与 c(nce) ----
    Eigen::MatrixXd G = Eigen::MatrixXd::Zero(nce, nf);
    Eigen::VectorXd cc = Eigen::VectorXd::Zero(nce);
    auto buildGC = [&]() {
        G.setZero();
        cc.setZero();
        for (int k = 0; k < nce; ++k) {
            const auto& ce = mw.ces[k];
            cc(k) = ce.constant;
            for (const auto& tm : ce.terms) {
                if (tm.coef == 0.0) continue;
                const int d = dm.safeDof(tm.node, tm.dof - 1);
                if (d < 0) continue;
                if (fidx[d] >= 0) G(k, fidx[d]) += tm.coef;
                else cc(k) -= tm.coef * cvalByDof[d];
            }
        }
    };

    // ---- 每步刷新 ratio → CE 系数 → G/c（步首冻结）----
    // refresh 在「初态」与「每步开头」各调用一次，故 ratioTrace 依次为
    // [初态 rm, step1 rm, ...]，与 out.points（含 t=0 的 step0）一一对齐；
    // 探针端 T3 行据此用 ratioTrace[i] 对应 points[i]（单 rule 语义）。
    auto refresh = [&](const Eigen::VectorXd& uf) {
        for (std::size_t i = 0; i < rules.size(); ++i) {
            const auto& r = rules[i];
            const double uabs = (masterFreeIdx[i] >= 0)
                              ? std::abs(uf(masterFreeIdx[i])) : 0.0;
            const double ratio = r.ratioAt(uabs);
            mw.ces[r.ceIndex].terms[r.termIndex].coef = r.base * ratio;
            if (ratioTrace) ratioTrace->push_back(ratio);
        }
        buildGC();
    };

    auto lambdaAt = [&](double t) -> double {
        return newmarkLambdaAt(opt, forceFreq, t);
    };

    // ---- 全空间展开（位移含刚体 cval；速度/加速度刚体=0）----
    auto expandDisp = [&](const Eigen::VectorXd& uf) {
        Eigen::VectorXd x = Eigen::VectorXd::Zero(nd);
        for (int j = 0; j < nf; ++j) x(freeDofs[j]) = uf(j);
        for (std::size_t i = 0; i < cdofs.size(); ++i) x(cdofs[i]) = cvals[i];
        return x;
    };
    auto expandRate = [&](const Eigen::VectorXd& vf) {
        Eigen::VectorXd x = Eigen::VectorXd::Zero(nd);
        for (int j = 0; j < nf; ++j) x(freeDofs[j]) = vf(j);
        return x;
    };

    // ---- 初态（零初始条件，与 ANSYS 一致）----
    Eigen::VectorXd u = Eigen::VectorXd::Zero(nf);
    Eigen::VectorXd v = Eigen::VectorXd::Zero(nf);
    Eigen::VectorXd a = Eigen::VectorXd::Zero(nf);
    Eigen::VectorXd lam = Eigen::VectorXd::Zero(nce);
    refresh(u);

    const double ctrlFull = dm.safeDof(opt.ctrlNode, opt.ctrlDof - 1);
    if (ctrlFull < 0) { out.error = "invalid_control_dof"; return out; }
    const int ctrlFree = fidx[ctrlFull];
    auto ctrlOf = [&](double& du, double& dv, double& da) {
        du = (ctrlFree >= 0) ? u(ctrlFree) : cvalByDof[ctrlFull];
        dv = (ctrlFree >= 0) ? v(ctrlFree) : 0.0;
        da = (ctrlFree >= 0) ? a(ctrlFree) : 0.0;
    };

    const double h = opt.beta * opt.dt * opt.dt;   // βΔt²
    const double ha = hhtAlpha;                     // HHT α
    const double gdt = opt.gamma * opt.dt;          // γΔt
    // 有效矩阵恒定（线性离散单元 + 常数 α），循环外算一次。
    // Schur 补：Meff 只 LDLT 分解一次；每步仅解 nce×nce 的
    // S' = h·G·Meff⁻¹·Gᵀ 与两次回代，替代每步 fullPivLu 稠密鞍点分解。
    const Eigen::MatrixXd Meff = M + (1.0 + ha) * gdt * C
                                 + (1.0 + ha) * h * K;
    Eigen::LDLT<Eigen::MatrixXd> ldlt(Meff);
    if (ldlt.info() != Eigen::Success) {
        out.error = "ce_effective_matrix_not_positive_definite";
        return out;
    }

    NewmarkPoint3D p0;
    p0.step = 0; p0.t = 0.0; p0.lambda = 0.0;
    double cu = 0.0, cv = 0.0, ca = 0.0;
    ctrlOf(cu, cv, ca);
    p0.ctrlDisp = cu; p0.ctrlVel = 0.0; p0.ctrlAcc = ca;
    p0.kinetic = 0.0; p0.strain = 0.0; p0.externalWork = 0.0;
    p0.converged = true;
    out.points.push_back(p0);
    if (stateTrace) {
        CeState3D s;
        s.u = expandDisp(u); s.v = expandRate(v); s.a = expandRate(a);
        stateTrace->push_back(std::move(s));
    }

    const int nSteps = static_cast<int>(std::ceil(opt.tEnd / opt.dt));
    bool allConv = true;

    for (int step = 1; step <= nSteps; ++step) {
        const double t = step * opt.dt;
        // 步首：用上一步末主位移刷新 ratio 与 G/c（与 ANSYS APDL 同口径）。
        refresh(u);

        // Newmark 预测
        const Eigen::VectorXd uPred =
            u + opt.dt * v + opt.dt * opt.dt * (0.5 - opt.beta) * a;
        const Eigen::VectorXd vPred =
            v + opt.dt * (1.0 - opt.gamma) * a;

        // HHT-α 有效方程：求解 (a_{n+1}, λ)
        //   Meff·a + Gᵀλ = b,   βΔt²·G·a = d
        const double tSh = t + ha * opt.dt;   // t_{n+1+α} = t + αΔt
        const Eigen::VectorXd Fext = lambdaAt(tSh) * Fref;
        const Eigen::VectorXd b =
            Fext - (1.0 + ha) * (C * vPred + K * uPred)
                 + ha * (C * v + K * u);
        const Eigen::VectorXd d = cc - G * uPred;

        // Schur 补求解 (a_{n+1}, λ)：
        //   X = Meff⁻¹·Gᵀ,  y = Meff⁻¹·b,  S' = h·G·X
        //   S'·λ = h·G·y − d,   a = y − X·λ
        const Eigen::MatrixXd X = ldlt.solve(G.transpose());
        const Eigen::VectorXd y = ldlt.solve(b);
        const Eigen::MatrixXd Sp = h * (G * X);
        const Eigen::VectorXd rhsLam = h * (G * y) - d;
        Eigen::LDLT<Eigen::MatrixXd> ldltS(Sp);
        lam = ldltS.solve(rhsLam);
        const Eigen::VectorXd aNew = y - X * lam;
        // 回代验残差：CE 线性相关时 S' 秩亏，LDLT 会给出伪解而不报错；
        // 直接回代原方程 (Meff·a+Gᵀλ, h·G·a) 算残差显式检出，避免静默输出错误时程。
        const Eigen::VectorXd r1 = Meff * aNew + G.transpose() * lam - b;
        const Eigen::VectorXd r2 = h * (G * aNew) - d;
        const double rhsNorm = std::sqrt(b.squaredNorm() + d.squaredNorm());
        if (!(std::sqrt(r1.squaredNorm() + r2.squaredNorm())
                <= 1.0e-9 * (1.0 + rhsNorm))) {
            out.error = "ce_constraint_rank_deficient";
            allConv = false;
            break;
        }

        const Eigen::VectorXd uNew = uPred + h * aNew;
        const Eigen::VectorXd vNew = vPred + gdt * aNew;

        // 能量（线性系统：动能 + 梯形应变/外功，仅趋势参考）
        double strainE = 0.0, workE = 0.0;
        strainE = 0.5 * uNew.dot(K * uNew);
        workE = 0.0;   // 由探针端不复用（保留字段一致性）

        u = uNew; v = vNew; a = aNew;

        ctrlOf(cu, cv, ca);
        NewmarkPoint3D p;
        p.step = step; p.t = t; p.lambda = lambdaAt(t);
        p.ctrlDisp = cu; p.ctrlVel = cv; p.ctrlAcc = ca;
        p.residual = 0.0; p.iterations = 1;
        p.kinetic = 0.5 * v.dot(M * v);
        p.strain = strainE; p.externalWork = workE;
        p.converged = true;
        out.points.push_back(p);
        if (stateTrace) {
            CeState3D s;
            s.u = expandDisp(u); s.v = expandRate(v); s.a = expandRate(a);
            stateTrace->push_back(std::move(s));
        }
    }

    out.steps = static_cast<int>(out.points.size()) - 1;
    out.converged = allConv && out.steps == nSteps;
    // ratioTrace 与 points 的对齐不变量（单 rule）：正常跑完全程时，初态 + 每步
    // 各 refresh 一次，size 应一致；不一致说明 step 推进与刷新脱钩（内部 bug）。
    if (allConv && ratioTrace && rules.size() == 1 &&
        ratioTrace->size() != out.points.size()) {
        out.error = "ratio_trace_size_mismatch";
    }
    const Eigen::VectorXd uFinal = expandDisp(u);
    const Eigen::VectorXd vFinal = expandRate(v);
    const Eigen::VectorXd aFinal = expandRate(a);
    out.u.assign(uFinal.data(), uFinal.data() + nd);
    out.v.assign(vFinal.data(), vFinal.data() + nd);
    out.a.assign(aFinal.data(), aFinal.data() + nd);
    return out;
}

}  // namespace fem
