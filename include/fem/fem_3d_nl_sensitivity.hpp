// ============================================================
// fem_3d_nl_sensitivity.hpp —— 索体系低秩敏感度算子 / 完整形状敏感度 K_shape（P3-3b）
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

// ==================== 索体系的低秩敏感度算子 ====================
//
// 索承结构里，凡是"动索参数 → 看索力怎么变"的问题，敏感度都是**低秩**的：
//
//     B   (nd×nc)：列 k = 索 k 的轴向方向向量 [-e_k; +e_k]
//     Kc  (nc)   ：dT_k/dLn_k（Ernst 切线，含垂度软化）
//     D   (nc)   ：dT_k/dL0_k（固定弦长，纯标量关系）
//     W   = K⁻¹B （一次分解，nc 次回代）
//     M   = I - Kc·(BᵀW)      （nc×nc）
//
// 有了它，下面两件事都不再需要"每根索扰动一次、重跑一次完整非线性求解"：
//
//   · 索长迭代的影响矩阵   J = ∂T_i/∂L0_j = M·D
//       推导：扰动 L0_j → 索 j 内力变化 D_j·ΔL0_j → 不平衡力 -D_j·b_j·ΔL0_j
//             → du = K⁻¹(-D_j b_j ΔL0_j) → 索 i 索力变化 -Kc_i b_iᵀ K⁻¹ b_j D_j ΔL0_j
//             加上 i=j 的直接项 D_i·ΔL0_j，整理即得 J = (I - Kc BᵀK⁻¹B)·D = M·D
//
//   · 成桥态几何迭代       (I + G)⁻¹，G = -K⁻¹B Kc Bᵀ（Woodbury，见 P3-3）
//
// 两者共用同一次矩阵分解：nc 根索的算价从 O(nc) 次非线性求解降到
// 1 次分解 + nc 次回代。对百根以上拉索的实桥，这是数量级的差别。

struct CableSensitivity3D {
    Eigen::MatrixXd B;      // nd×nc
    Eigen::VectorXd Kc;     // nc：dT/dLn
    Eigen::VectorXd D;      // nc：dT/dL0
    Eigen::MatrixXd W;      // nd×nc：K⁻¹B
    Eigen::MatrixXd M;      // nc×nc：I - Kc·(BᵀW)
};

inline CableSensitivity3D cableSensitivity3D(const Model3D& m, const DofMap3D& dm,
                                             const std::vector<int>& cableIds,
                                             const std::vector<double>& u,
                                             const std::vector<double>& tension,
                                             const std::vector<char>& isT,
                                             const NLTangent3D& tan) {
    const int nd = dm.nDofs;
    const int nc = static_cast<int>(cableIds.size());
    CableSensitivity3D s;
    s.B = Eigen::MatrixXd::Zero(nd, nc);
    s.Kc = Eigen::VectorXd::Zero(nc);
    s.D = Eigen::VectorXd::Zero(nc);
    for (int k = 0; k < nc; ++k) {
        const Element3D* e = nullptr;
        for (const auto& q : m.elements) if (q.id == cableIds[k]) { e = &q; break; }
        if (!e) throw std::runtime_error("索敏感度：找不到单元 " + std::to_string(cableIds[k]));
        const int s1 = dm.dofStart[dm.index.at(e->n1)];
        const int s2 = dm.dofStart[dm.index.at(e->n2)];
        Vec3 p1 = m.nodes.at(e->n1), p2 = m.nodes.at(e->n2);
        for (int a = 0; a < 3; ++a) { p1[a] += u[s1 + a]; p2[a] += u[s2 + a]; }
        const Vec3 d3 = p2 - p1;
        const double Ln = d3.norm();
        if (Ln < 1e-12) throw std::runtime_error("索敏感度：索 "
                                                 + std::to_string(cableIds[k]) + " 弦长退化");
        const Vec3 ev = d3 / Ln;
        const double Lh = std::sqrt(d3.x() * d3.x() + d3.y() * d3.y());
        const double L0 = (e->L0 > 0.0) ? e->L0 : Ln;
        for (int a = 0; a < 3; ++a) {
            if (isT[s1 + a]) s.B(s1 + a, k) = -ev[a];
            if (isT[s2 + a]) s.B(s2 + a, k) = +ev[a];
        }
        const double EA = e->E * e->A;
        // 松弛索（T ≤ 0）不提供刚度，也不参与敏感度——否则会给 Newton 一个
        // "这根索还能拉"的错误方向。
        s.Kc(k) = (tension[k] > 0.0)
                      ? cableErnstModulus(e->E, e->A, e->w, Lh, tension[k], L0) * e->A / L0
                      : 0.0;
        // D = ∂T/∂L0（固定弦长）：只是标量关系，中心差分代价可忽略且不会推错
        const double h = 1e-7 * L0;
        s.D(k) = (cableTensionFromChord(Ln, L0 + h, EA, e->w, Lh)
                  - cableTensionFromChord(Ln, L0 - h, EA, e->w, Lh)) / (2.0 * h);
    }
    Factorization3D fac(tan.K, SolverType::SimplicialLDLT, false);
    s.W = fac.solveMulti(s.B);
    for (int d = 0; d < nd; ++d) if (!isT[d]) s.W.row(d).setZero();
    s.M = Eigen::MatrixXd::Identity(nc, nc) - s.Kc.asDiagonal() * (s.B.transpose() * s.W);
    if (getenv("FEM_NL_DIAG")) {
        // λ_k = Kc_k·b_kᵀK⁻¹b_k ∈ (0,1)：→1 表示"索刚度远大于结构其余刚度"，
        // (I+G) 的对应特征值 1-λ → 0，Newton 步会被放大 1/(1-λ) 倍。
        double lmin = 1e30, lmax = -1e30;
        for (int k = 0; k < nc; ++k) {
            const double lam = s.Kc(k) * (s.B.transpose() * s.W)(k, k);
            lmin = std::min(lmin, lam); lmax = std::max(lmax, lam);
        }
        const Eigen::VectorXcd ev = s.M.eigenvalues();
        double emin = 1e30;
        for (int k = 0; k < ev.size(); ++k) emin = std::min(emin, std::abs(ev(k)));
        std::printf("  [diag] λ∈[%.4g, %.4g]，|M 最小特征值|=%.4g\n", lmin, lmax, emin);
    }
    return s;
}

// ==================== 完整形状敏感度 K_shape（P3-3b） ====================
//
// 背景：cableSensitivity3D 给出的低秩 G = -K⁻¹B·Kc·Bᵀ 只计入
//   「移动锚点 → 索弦长变 → 索力变 → 节点位移变」，
// 漏掉了「梁的参考轴方向、无应力长度 L0、局部刚度 Kl12 随参考构形 X 变」
// 以及「缆索自重外荷载随几何变」。这些项影响 Newton 的收敛率，但不影响
// 最终解——闭合误差本身是精确的，线搜索按实际误差判据，不动点步保收敛。
//
// 完整口径（推导）：
//     平衡      R(X,u) = F_ext(X) - F_int(X,u) = 0
//     全微分    ∂R/∂X·dX - K_t·du = 0        （K_t = ∂F_int/∂u）
//     ⇒         du/dX = K_t⁻¹·∂R/∂X = -K_t⁻¹·K_shape
//     其中      K_shape = ∂(F_int - F_ext)/∂X |_{u fixed} = -∂R/∂X
// 闭合残差 Fv = ΔX + u(X)，Newton 步 δ = -(I + G_full)⁻¹·Fv，
// G_full = du/dX。K_shape 不再是 nc 秩 ⇒ **不能再用 Woodbury（nc×nc）**，
// 只能在 isT 子空间显式组装并做一次 nt×nt 稠密求解。
//
// 实现纪律（与 solveModel3DNonlinear 的 Fext / assemble 逐项同源）：
//  · **列**只取 isT 自由度（未被硬约束、弹性支承占用的平动 dof）：几何
//    闭合的未知量只有节点坐标，转角不是未知量。
//  · **行必须保留全部自由自由度**（含转角与弹性支承）：改变梁参考轴方向
//    会改变端弯矩，转角平衡方程的右端项不为零。只对**硬约束**行清零
//    （K_t 已施加 Dirichlet，行列清零、对角置 1）。早期实现把「非 isT 行」
//    一起清零，等于假设转角不随 X 变，G_full 因此仍是近似的 —— 差分对拍
//    在小模型上过关，但实桥上 Newton 只线性收敛，实测比低秩还慢。
//  · 每列做中心差分，**保持全局 u 不变**，只重建受扰动节点相连的
//    CRElemData（p1/p2、E0、L0、Kl12 都随之变）后装配 F_int。
//    这是 2·|isT| 次**装配**，不是 2·|isT| 次非线性求解。
//  · F_ext 中随 X 变化的部分（缆索自重用几何弦长时）每次重算，不缓存。
//  · 最终只把 G_full 的 isT 行取出来组成 nt×nt 的闭合 Jacobian。
//
// 过程量与 oracle 见 USER_MANUAL.md §9.8 / test_shape_sensitivity_3d.cpp。
// 本实现默认**不接入**生产路径，由 ErectionGeometryOptions3D::sensitivity
// 显式选择；默认 LowRank 分支数值逐位不变。

struct ShapeSensitivityOptions3D {
    double fdStep = 1e-5;      // 中心差分步长（m）；对 10~1000 m 跨径都安全
    bool verbose = false;
};

struct ShapeSensitivityResult3D {
    Eigen::MatrixXd Kshape;     // nd×nt：∂(F_int-F_ext)/∂X（非 isT 行已清零）
    Eigen::MatrixXd Gfull;      // nt×nt：isT 子空间的 du/dX = -K_t⁻¹·K_shape
    std::vector<int> tdofs;     // isT 自由度在全局 dof 中的下标
    int assemblies = 0;         // 装配次数（= 2·nt，诊断量）
    double fdStep = 0.0;
    double kShapeMax = 0.0;     // |K_shape| 最大元（N/m）
    double gMax = 0.0;          // |G_full| 最大元（无量纲）
};

// 固定 u 装配平衡残差 R = F_ext - F_int。
// 必须与 solveModel3DNonlinear 里的 Fext 构造和 assemble(Fint,...) 逐项一致：
// 节点荷载、弹性支承 k·value、缆索自重 w·Lc/2、弹簧内力 k·u；初应变/收缩
// 已由 crElementInternal 计入单元内力，不再单独进外荷载。
// eds 必须是用**当前 m.nodes** 构建的 CRElemData（与 m.elements 同序）。
inline Eigen::VectorXd crShapeResidual3D(const Model3D& m, const DofMap3D& dm,
                                         const std::vector<CRElemData>& eds,
                                         const Eigen::VectorXd& u) {
    const int nd = dm.nDofs;
    struct Spring { int dof; double k, val; };
    std::vector<Spring> springs;
    for (const auto& c : m.constraints) {
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0) continue;
        if (c.k > 0.0) springs.push_back({d, c.k, c.value});
    }

    Eigen::VectorXd Fext = Eigen::VectorXd::Zero(nd);
    for (const auto& [node, dof, val] : m.loads) {
        const int d = dm.safeDof(node, dof - 1);
        if (d >= 0) Fext(d) += val;
    }
    for (const auto& s : springs) Fext(s.dof) += s.k * s.val;
    for (const auto& e : m.elements) {
        if (e.type != "CABLE" || e.w <= 0.0) continue;
        // Lc 用几何弦长时随 X 变，必须每次重算（与 solveModel3DNonlinear 同源）。
        const double Lc = (e.L0 > 0.0) ? e.L0
                                       : (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
        const double half = -0.5 * e.w * Lc;
        const int d1 = dm.safeDof(e.n1, 2), d2 = dm.safeDof(e.n2, 2);
        if (d1 >= 0) Fext(d1) += half;
        if (d2 >= 0) Fext(d2) += half;
    }

    Eigen::VectorXd Fint = Eigen::VectorXd::Zero(nd);
    Eigen::Matrix<double, 14, 1> ue, fe;
    for (const auto& ed : eds) {
        ue.setZero();
        for (int k = 0; k < ed.n; ++k) ue[k] = u(ed.gdofs[k]);
        fe.setZero();
        crElementInternal(ed, ue, fe, false);
        for (int k = 0; k < ed.n; ++k) Fint(ed.gdofs[k]) += fe[k];
    }
    for (const auto& s : springs) Fint(s.dof) += s.k * u(s.dof);
    return Fext - Fint;
}

inline ShapeSensitivityResult3D computeShapeSensitivity3D(
        const Model3D& m0, const DofMap3D& dm,
        const std::vector<double>& uVec,
        const std::vector<char>& isT,
        const NLTangent3D& tan,
        const ShapeSensitivityOptions3D& opt = {}) {
    const int nd = dm.nDofs;
    if (static_cast<int>(uVec.size()) != nd)
        throw std::runtime_error("形状敏感度：位移向量长度与自由度数不符");
    if (opt.fdStep <= 0.0)
        throw std::runtime_error("形状敏感度：中心差分步长必须为正");

    ShapeSensitivityResult3D out;
    out.fdStep = opt.fdStep;
    for (int d = 0; d < nd; ++d) if (isT[d]) out.tdofs.push_back(d);
    const int nt = static_cast<int>(out.tdofs.size());
    if (nt == 0) throw std::runtime_error("形状敏感度：没有可动平动自由度");

    Eigen::VectorXd u = Eigen::VectorXd::Zero(nd);
    for (int d = 0; d < nd; ++d) u(d) = uVec[d];

    Model3D m = m0;
    std::vector<CRElemData> eds;
    eds.reserve(m.elements.size());
    for (const auto& e : m.elements) eds.push_back(crMakeElemData(m, e, dm));

    // dof → (节点在 dm.nodeIds 中的下标, 节点内分量 a)
    auto locate = [&](int dof, int& nodeIdx, int& comp) {
        for (std::size_t i = 0; i < dm.nodeIds.size(); ++i) {
            if (dof >= dm.dofStart[i] && dof < dm.dofStart[i] + dm.dofCount[i]) {
                nodeIdx = static_cast<int>(i);
                comp = dof - dm.dofStart[i];
                return true;
            }
        }
        return false;
    };

    out.Kshape = Eigen::MatrixXd::Zero(nd, nt);
    for (int j = 0; j < nt; ++j) {
        const int dof = out.tdofs[j];
        int ni = -1, a = -1;
        if (!locate(dof, ni, a) || a > 2) continue;   // isT 只可能是平动 0..2
        const int nid = dm.nodeIds[ni];
        std::vector<std::size_t> affected;
        for (std::size_t ei = 0; ei < m.elements.size(); ++ei)
            if (m.elements[ei].n1 == nid || m.elements[ei].n2 == nid)
                affected.push_back(ei);

        // 只重建受影响单元；其余 CRElemData 沿用收敛构形的计算结果。
        auto rebuild = [&](double dh) {
            m.nodes[nid][a] += dh;
            for (auto ei : affected) eds[ei] = crMakeElemData(m, m.elements[ei], dm);
        };
        rebuild(+opt.fdStep);
        const Eigen::VectorXd Rp = crShapeResidual3D(m, dm, eds, u);
        rebuild(-2.0 * opt.fdStep);
        const Eigen::VectorXd Rm = crShapeResidual3D(m, dm, eds, u);
        rebuild(+opt.fdStep);                         // 复原，供下一列使用
        out.assemblies += 2;
        // K_shape = -∂R/∂X
        for (int d = 0; d < nd; ++d)
            out.Kshape(d, j) = -(Rp(d) - Rm(d)) / (2.0 * opt.fdStep);
    }
    // 只清硬约束行（与 solveModel3DNonlinear 的 applyDirichlet 一致）。
    // 转角行、弹性支承行必须保留：它们是自由自由度，X 扰动会通过梁的
    // 参考方向改变其平衡方程右端项。
    std::vector<char> isC(nd, 0);
    for (const auto& c : m0.constraints) {
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d < 0 || c.k > 0.0) continue;
        isC[d] = 1;
    }
    for (int d = 0; d < nd; ++d)
        if (isC[d]) out.Kshape.row(d).setZero();
    out.kShapeMax = out.Kshape.cwiseAbs().maxCoeff();

    // 一次分解 + nt 次回代；约束行因 K_shape 清零而解出 0。
    Factorization3D fac(tan.K, SolverType::SimplicialLDLT, false);
    const Eigen::MatrixXd Gcol = -fac.solveMulti(out.Kshape);   // nd×nt = du/dX
    out.Gfull = Eigen::MatrixXd(nt, nt);
    for (int i = 0; i < nt; ++i)
        for (int j = 0; j < nt; ++j) out.Gfull(i, j) = Gcol(out.tdofs[i], j);
    out.gMax = out.Gfull.cwiseAbs().maxCoeff();
    if (opt.verbose)
        std::printf("  [shape] nt=%d  装配=%d  |K_shape|max=%.4g N/m  |G_full|max=%.4g\n",
                    nt, out.assemblies, out.kShapeMax, out.gMax);
    return out;
}


}  // namespace fem
