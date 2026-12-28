// ============================================================
// fem_3d_nl_solve.hpp —— 非线性求解器：Newton/弧长选项与结果、solveModel3DNonlinear
//
// 本文件由 fem_3d.hpp 拆分脚本于 2026-12-28 从 fem_3d_nl.hpp
// 拆出，内容逐行原样搬运；通常不直接包含本文件，改用
// fem_3d_nl.hpp（umbrella，按依赖顺序聚合全部子头）。
// ============================================================
#pragma once

#include "fem_3d.hpp"
#include "section.hpp"   // 第二十一次力学③：纤维本构 materialStress / sectionResponse

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

// ==================== 非线性求解器 ====================

struct NonlinearOptions3D {
    int loadSteps = 10;          // 荷载步数（1 = 一步加载）
    int maxIter = 30;            // 每荷载步最大 Newton 迭代
    double tolForce = 1e-6;      // 残差相对外荷载范数
    double tolDisp = 1e-9;       // 位移增量相对范数
    bool verbose = false;
    // Newton 迭代内复用符号分解（只做数值分解）。默认开；关掉可用于对照计时。
    bool reuseFactorization = true;
    // 线性求解后端。默认 SimplicialLDLT；装了 SuiteSparse 时可显式选 CHOLMOD
    // （大规模稀疏上通常快数倍——这是把 P1-7 里"从未接到求解路径"的 CHOLMOD
    // 真正用起来的地方）。不可用时 Factorization3D 会自动回退。
    SolverType solver = SolverType::SimplicialLDLT;
    // 阶段求解里 `TENSION=` 调索（iterateCableUnstrainedLengths）的索力相对容差。
    // 这是**外层**索长迭代的判据，与上面 tolForce / tolDisp（内层 Newton）不是
    // 同一层，所以不放在一起命名。
    //
    // 默认 1e-4 是历史口径，既有归档结果的严格哈希基线就是按它冻结的：
    // **改默认值会让所有含 TENSION= 的阶段算例 .nlstage.txt 变化**。
    // 需要下料级精度（0.1 mm）时由 CLI 的 `--tol-tension=` 显式覆盖。
    // 量级参考：10 m 索 1e-4 → 约 1 mm 索力对应长度误差；1e-8 → 约 1e-4 mm。
    double tolTensionStage = 1e-4;
};

// ---- 内层 Newton 过程留痕（只记录，不参与任何判据 / 步长 / 收敛计算）----
// 与外层索长迭代 / 几何闭合的 IterationTrace3D 是两层不同的迭代：外层改模型
// 参数（L0 或制造线形 ΔX），内层在给定模型上做共转列式 Newton + 荷载步求平衡。
// 这一层以前只打印在 verbose 控制台里，结果文件里完全没有；暴露它是为了能
// 从计算书直接看出「本次平衡是否真收敛、残差按什么量级降下来」。
struct NewtonStep3D {
    int loadStep = 0;        // 荷载步 1..loadSteps
    int iter = 0;            // 步内 Newton 迭代 1..maxIter
    double lambda = 0.0;     // 荷载因子 λ = loadStep / loadSteps
    double residual = 0.0;   // |R|（自由自由度，力）
    double du = 0.0;         // |du|（自由自由度，位移）
    double ref = 0.0;        // |Ftarget|，残差判据的参考范数
    bool refactor = false;   // 本迭代是否重建了符号分解（稀疏模式变化 / 首次）
    bool converged = false;  // 本迭代满足收敛判据，随后 break
};

struct NewtonTrace3D {
    int loadSteps = 0;
    int maxIter = 0;
    double tolForce = 0.0, tolDisp = 0.0;
    int totalIterations = 0;
    int refactorizations = 0;
    bool converged = false;
    double residualFirst = 0.0, residualLast = 0.0;
    std::vector<NewtonStep3D> steps;
};

struct NonlinearResult3D {
    bool converged = false;
    int totalIterations = 0;
    int steps = 0;
    NewtonTrace3D trace;                                // 内层 Newton 逐迭代留痕
    std::vector<double> u;                              // 自由度位移（含转角向量）
    std::vector<int> elemIds;                           // 单元 id（与下列数组同序）
    std::vector<std::vector<double>> localForces;       // 单元局部端力
    std::vector<double> axial;                          // 轴力（拉为正）
    std::vector<double> Ln;                             // 变形后弦长
};

// 收敛构形的切线（供成桥态几何迭代、影响矩阵复用分解等使用）。
// K 已施加 Dirichlet（约束行/列清零、对角置 1），可直接分解回代。
struct NLTangent3D {
    SparseMat3D K;
    std::vector<int> cdofs;
};

// 三维几何非线性静力求解（Newton + 荷载步，共转列式）。
// 只使用节点荷载（3D 内核无单元荷载面荷载需预先转为节点力）。
// tangent 非空时，额外返回收敛构形的一致切线（用于敏感度/影响矩阵）。
inline NonlinearResult3D solveModel3DNonlinear(const Model3D& m,
                                               const NonlinearOptions3D& opt = {},
                                               NLTangent3D* tangent = nullptr) {
    validateShear3DModel(m);
    for (const auto& e : m.elements)
        if (!e.releases.empty())
            throw std::runtime_error(
                "三维非线性分析暂不支持梁端释放（*RELEASE）；仅线性静力/阶段可用");
    NonlinearResult3D out;
    const DofMap3D dm = buildDofMap3D(m);
    const int nd = dm.nDofs;

    // ---- 单元数据（参考构形）----
    std::vector<CRElemData> eds;
    eds.reserve(m.elements.size());
    for (const auto& e : m.elements) {
        if (!m.nodes.count(e.n1) || !m.nodes.count(e.n2))
            throw std::runtime_error("单元 " + std::to_string(e.id) + " 引用了不存在的节点");
        eds.push_back(crMakeElemData(m, e, dm));
    }

    // ---- 约束：硬约束（含支座沉降）与弹性支承分类 ----
    std::vector<char> isC(nd, 0);
    std::vector<int> cdofs;
    std::vector<double> cvals;
    struct Spring { int dof; double k; double val; };
    std::vector<Spring> springs;
    for (const auto& c : m.constraints) {
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;                    // 纯轴向节点没有该转动自由度
        if (c.k > 0.0) { springs.push_back({d, c.k, c.value}); continue; }
        isC[d] = 1;
        auto it = std::find(cdofs.begin(), cdofs.end(), d);
        if (it == cdofs.end()) { cdofs.push_back(d); cvals.push_back(c.value); }
        else cvals[std::distance(cdofs.begin(), it)] = c.value;
    }

    // ---- 外荷载（节点荷载；初应变/收缩已计入单元内力，不再进外荷载）----
    Eigen::VectorXd Fext = Eigen::VectorXd::Zero(nd);
    for (const auto& [node, dof, val] : m.loads) {
        const int d = dm.safeDof(node, dof - 1);
        if (d >= 0) Fext(d) += val;
    }
    for (const auto& s : springs) Fext(s.dof) += s.k * s.val;
    // 缆索自重：两端各承担 w·L0/2（向下）。
    // 物理上索把自重传给锚固点，弦向只传索力，故这里按外荷载施加。
    for (const auto& e : m.elements) {
        if (e.type != "CABLE" || e.w <= 0.0) continue;
        const double Lc = (e.L0 > 0.0) ? e.L0
                                       : (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
        const double half = -0.5 * e.w * Lc;
        const int d1 = dm.safeDof(e.n1, 2);      // dof 3 = z（竖向）
        const int d2 = dm.safeDof(e.n2, 2);
        if (d1 >= 0) Fext(d1) += half;
        if (d2 >= 0) Fext(d2) += half;
    }
    // 单元机械等效节点荷载（opt-in，与线性内核 elementEquivalentLoad3D 同源）：
    // 覆盖阶段分布荷载与阶段重力/自重；温度与 κ0 已由 crMakeElemData 通过
    // istrnEff / k0y 作为初应变/初曲率计入内力侧，绝不能再进 Fext 重复施加。
    // 按参考构形 p1/p2 冻结为保守外力（死荷载），小变形极限与线性内核逐项一致；
    // 这些字段全空时整段早退，既有非线性算例逐位不变。
    const bool hasMechEquivLoad = !m.elemLoads.empty() || !m.gravityLoads.empty()
        || m.g.squaredNorm() > 0.0 || !m.selfWeights.empty();
    if (hasMechEquivLoad) {
        Model3D mEq = m;
        mEq.uniformTemp = 0.0;
        mEq.elemTemps.clear();
        mEq.tempProfiles.clear();
        for (auto& e : mEq.elements) { e.k0y = 0.0; e.k0z = 0.0; }
        for (const auto& e : mEq.elements) {
            const Eigen::VectorXd fe = elementEquivalentLoad3D(mEq, e);
            if (fe.size() == 0 || fe.cwiseAbs().maxCoeff() == 0.0) continue;
            const std::vector<int> g = elementGdofs3D(dm, e);
            for (std::size_t r = 0; r < g.size() && r < static_cast<std::size_t>(fe.size()); ++r)
                if (g[r] >= 0) Fext(g[r]) += fe(r);
        }
    }

    // ---- 约束方程 CE（索鞍顶推 opt-in，与线性内核 fem_3d.hpp 同数学）----
    // Π=½·p·(Σci·ui−b)² ⇒ 内力侧 Fint(d) += p·ck·(Σci·ui−b)，
    // 刚度侧 K(dk,dj) += p·ck·cj；常数项 p·ck·b 作为外力进 Fext（同源 K0/F0）。
    // m.ces 为空时本段零开销——既有算例逐位不变。
    const double cePenalty = [&]() -> double {
        if (m.ces.empty()) return 0.0;
        if (m.cePenalty > 0.0) return m.cePenalty;   // 与 effectiveCePenalty3D 一致
        DofMap3D dmCe = dm;                          // assembleStiffness3D 取非 const 引用
        const SparseMat3D Kst = assembleStiffness3D(m, dmCe);
        const double md = Kst.diagonal().cwiseAbs().maxCoeff();
        return 1e8 * (md > 0.0 ? md : 1.0);
    }();
    struct CeDofTerm { int dof; double coef; };
    struct CeEntry { std::vector<CeDofTerm> terms; double b; };
    std::vector<CeEntry> ceEntries;
    if (!m.ces.empty()) {
        for (const auto& ce : m.ces) {
            std::map<int, double> cmap;
            for (const auto& t : ce.terms) {
                if (t.dof < 1 || t.dof > 6)
                    throw std::runtime_error("CE " + std::to_string(ce.id)
                                             + " 自由度必须在 1~6 之间");
                const int d = dm.safeDof(t.node, t.dof - 1);
                if (d < 0)
                    throw std::runtime_error("CE " + std::to_string(ce.id)
                                             + " 引用了节点 " + std::to_string(t.node)
                                             + " 不存在的自由度 " + std::to_string(t.dof));
                cmap[d] += t.coef;
            }
            CeEntry en; en.b = ce.constant;
            // 常数项只进内力侧（见 assemble 的 Σci·ui−b），不要再进 Fext，
            // 否则平衡时得 Σci·ui=2b（顶推量翻倍）。
            for (const auto& [d, c] : cmap)
                if (c != 0.0) en.terms.push_back({d, c});
            ceEntries.push_back(std::move(en));
        }
    }

    // Newton 迭代用的可复用分解（整个求解只 compute 一次，其余 refactorize）
    std::unique_ptr<Factorization3D> fac;

    // ---- 状态：位移（约束自由度直接置为指定值）----
    Eigen::VectorXd u = Eigen::VectorXd::Zero(nd);
    for (std::size_t i = 0; i < cdofs.size(); ++i) u(cdofs[i]) = cvals[i];

    // 单元位移提取缓冲
    auto gather = [&](const CRElemData& ed, Eigen::Matrix<double, 14, 1>& ue) {
        ue.setZero();
        for (int k = 0; k < ed.n; ++k) ue[k] = u(ed.gdofs[k]);
    };

    // 组装 F_int 与 K_t（K_t 可跳过）
    //
    // 稀疏模式"单调增长"：位置一旦进入 pattern 就不再移除，只有新增时才
    // 触发重新分解。这是 Newton 迭代里复用符号分解的前提——Eigen 的
    // factorize() 要求矩阵稀疏结构逐次不变，若模式抖动就会读到错误的符号
    // 分解（表现为 Newton 突然不收敛）。
    //
    // 关键坑：pattern 不能在 u=0 时一次性定死。几何刚度 Kσ 正比于内力，
    // 在参考态恒为零，它的非零位置此刻全部落在阈值以下；一旦结构受力，
    // Kσ 出现而 pattern 里没有 → 切线缺一大块 → 收敛失败（实测即如此）。
    // 单调增长让 Kσ 的结构在第一次受力时自动补进来，之后就稳定了。
    std::vector<std::vector<std::pair<int, int>>> pat;
    std::vector<std::vector<char>> inPat;
    bool patChanged = false;

    auto assemble = [&](Eigen::VectorXd& Fint, SparseMat3D& K, bool wantK) {
        Fint = Eigen::VectorXd::Zero(nd);
        std::vector<Eigen::Triplet<double>> trips;
        Eigen::Matrix<double, 14, 1> ue;
        Eigen::Matrix<double, 14, 1> fe;
        Eigen::Matrix<double, 14, 14> Ke;
        if (wantK && pat.empty()) {
            pat.resize(eds.size());
            inPat.assign(eds.size(), std::vector<char>(196, 0));
        }
        for (std::size_t ei = 0; ei < eds.size(); ++ei) {
            const auto& ed = eds[ei];
            gather(ed, ue);
            crElementInternal(ed, ue, fe, wantK, wantK ? &Ke : nullptr);
            for (int k = 0; k < ed.n; ++k) Fint(ed.gdofs[k]) += fe[k];
            if (!wantK) continue;
            const double scale = std::max(1.0, Ke.topLeftCorner(ed.n, ed.n).cwiseAbs().maxCoeff());
            for (int r = 0; r < ed.n; ++r)
                for (int c = 0; c < ed.n; ++c) {
                    const double v = Ke(r, c);
                    const int p = r * 14 + c;
                    if (inPat[ei][p]) {
                        trips.emplace_back(ed.gdofs[r], ed.gdofs[c], v);
                    } else if (std::abs(v) > 1e-12 * scale) {
                        inPat[ei][p] = 1;
                        pat[ei].push_back({r, c});
                        trips.emplace_back(ed.gdofs[r], ed.gdofs[c], v);
                        patChanged = true;
                    }
                }
        }
        // 弹性支承：内力侧为 k·u（等效外荷载 k·value 已计入 Fext）
        for (const auto& s : springs) Fint(s.dof) += s.k * u(s.dof);
        // 约束方程 CE：内力侧 p·ck·(Σci·ui−b)；常数项 p·ck·b 已在 Fext。
        for (const auto& en : ceEntries) {
            double sum = -en.b;
            for (const auto& t : en.terms) sum += t.coef * u(t.dof);
            for (const auto& t : en.terms)
                Fint(t.dof) += cePenalty * t.coef * sum;
        }
        if (wantK) {
            // 注意：K 在这里才被构造，弹簧的对角项必须放在构造之后写入，
            // 否则会写到默认构造的 0×0 矩阵上。
            K = SparseMat3D(nd, nd);
            K.setFromTriplets(trips.begin(), trips.end());
            for (const auto& s : springs) K.coeffRef(s.dof, s.dof) += s.k;
            // CE 刚度：K(dk,dj) += p·ck·cj（位置固定，不进单调 pattern，
            // 故 Newton 复用符号分解时结构不变）。
            for (const auto& en : ceEntries)
                for (const auto& a : en.terms)
                    for (const auto& b : en.terms)
                        K.coeffRef(a.dof, b.dof) += cePenalty * a.coef * b.coef;
            K.makeCompressed();
        }
    };

    // ---- 初始切线：顺带做零刚度自由度诊断（沿用线性内核的严格检查）----
    {
        Eigen::VectorXd Fint0;
        SparseMat3D K0;
        assemble(Fint0, K0, true);
        for (int d = 0; d < nd; ++d) {
            if (isC[d] || K0.coeff(d, d) != 0.0) continue;
            int owner = -1;
            for (std::size_t i = 0; i < dm.nodeIds.size(); ++i) {
                if (d >= dm.dofStart[i] && d < dm.dofStart[i] + dm.dofCount[i]) {
                    owner = dm.nodeIds[i];
                    break;
                }
            }
            throw std::runtime_error(
                "非线性三维求解：零刚度自由度——节点 " + std::to_string(owner) +
                " 的第 " + std::to_string(d - dm.dofStart[dm.index.at(owner)] + 1) +
                " 个自由度未约束且未被任何单元连接");
        }
    }

    // ---- Newton + 荷载步 ----
    const int nSteps = std::max(1, opt.loadSteps);
    const double Fnorm = Fext.norm();
    out.trace.loadSteps = nSteps;
    out.trace.maxIter = opt.maxIter;
    out.trace.tolForce = opt.tolForce;
    out.trace.tolDisp = opt.tolDisp;
    bool ok = true;
    for (int istep = 1; istep <= nSteps && ok; ++istep) {
        const double lam = static_cast<double>(istep) / nSteps;
        const Eigen::VectorXd Ftarget = lam * Fext;
        for (int iter = 0; iter < opt.maxIter; ++iter) {
            Eigen::VectorXd Fint;
            SparseMat3D K;
            assemble(Fint, K, true);
            Eigen::VectorXd R = Ftarget - Fint;
            // 约束自由度：增量恒为 0（u 已含指定位移）
            std::vector<double> zeros(cdofs.size(), 0.0);
            applyDirichlet(K, R, cdofs, zeros);
            // 复用符号分解：矩阵结构不变，只有数值变 → 只做数值分解，
            // 省掉重复的符号分解与列排序（大模型上通常是 factorize 的大头）。
            const bool didRefactor = !fac || patChanged || !opt.reuseFactorization;
            if (didRefactor) {
                fac.reset(new Factorization3D(K, opt.solver, false));
                patChanged = false;
                ++out.trace.refactorizations;
            } else {
                fac->refactorize(K);
            }
            const Eigen::VectorXd du = fac->solve(R);

            // 收敛判据（只看自由自由度）
            double rn = 0.0, fn = 0.0, dn = 0.0;
            for (int d = 0; d < nd; ++d) {
                if (isC[d]) continue;
                rn += R(d) * R(d);
                fn += Ftarget(d) * Ftarget(d);
                dn += du(d) * du(d);
            }
            u += du;
            for (std::size_t i = 0; i < cdofs.size(); ++i) u(cdofs[i]) = cvals[i];
            ++out.totalIterations;
            NewtonStep3D ns;
            ns.loadStep = istep;
            ns.iter = iter + 1;
            ns.lambda = lam;
            ns.residual = std::sqrt(rn);
            ns.du = std::sqrt(dn);
            ns.ref = std::sqrt(fn);
            ns.refactor = didRefactor;
            ns.converged = (ns.residual <= opt.tolForce * std::max(ns.ref, 1e-12) ||
                            ns.du <= opt.tolDisp * std::max(1.0, u.norm()));
            out.trace.steps.push_back(ns);   // 只留痕；判据数值与改动前逐位一致
            if (opt.verbose) {
                std::printf("  步 %d/%d 迭代 %d: |R|=%.3e  |du|=%.3e\n",
                            istep, nSteps, iter + 1, ns.residual, ns.du);
            }
            if (ns.converged) break;
            if (iter == opt.maxIter - 1) ok = false;   // 未收敛
        }
        out.steps = istep;
    }
    out.trace.converged = ok;
    out.trace.totalIterations = out.totalIterations;
    if (!out.trace.steps.empty()) {
        out.trace.residualFirst = out.trace.steps.front().residual;
        out.trace.residualLast = out.trace.steps.back().residual;
    }
    out.converged = ok;
    if (!ok) throw std::runtime_error("非线性求解未收敛：达到最大迭代次数");

    // ---- 收敛构形的一致切线（可选导出）----
    // 成桥态几何迭代用它做低秩 Newton；影响矩阵 J = M·D 由
    // cableSensitivity3D 复用**这一次分解** + nc 次回代闭式给出
    // （P3-2b 已实现，不再是待办），不用为每根索扰动重跑一次完整非线性
    // 求解。J 冻结复用直到残差停滞才重建，重建次数见 [LENGTH] 的
    // SENS JREBUILD。
    if (tangent) {
        Eigen::VectorXd Fint;
        SparseMat3D Kt;
        assemble(Fint, Kt, true);
        Eigen::VectorXd dummy = Eigen::VectorXd::Zero(nd);
        std::vector<double> zeros(cdofs.size(), 0.0);
        applyDirichlet(Kt, dummy, cdofs, zeros);
        tangent->K = Kt;
        tangent->cdofs = cdofs;
    }

    // ---- 结果输出 ----
    out.u = toStdVec(u);
    Eigen::Matrix<double, 14, 1> ue, fe, q;
    for (const auto& ed : eds) {
        gather(ed, ue);
        q.setZero();
        double ax = 0.0;
        crElementInternal(ed, ue, fe, false, nullptr, &q, &ax);
        out.elemIds.push_back(ed.id);
        out.axial.push_back(ax);
        // 变形后弦长
        const int off = (ed.n == 14) ? 7 : ((ed.n == 12) ? 6 : 3);
        const Vec3 p1c = ed.p1 + ue.segment<3>(0);
        const Vec3 p2c = ed.p2 + ue.segment<3>(off);
        out.Ln.push_back((p2c - p1c).norm());
        std::vector<double> qv;
        const int nq = (ed.n == 14) ? 14 : ((ed.n == 12) ? 12 : 2);
        for (int i = 0; i < nq; ++i) qv.push_back(q[i]);
        out.localForces.push_back(qv);
    }
    return out;
}


}  // namespace fem
