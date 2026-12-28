#pragma once

// 3D 模态与屈曲。2026-12-28 自 fem_3d.hpp 拆出（内容逐行未改）。
#include "fem_3d_solve.hpp"

namespace fem {

// ==================== 3D 模态 / 屈曲 ====================

struct ModalResult3D {
    std::vector<double> frequencies;              // Hz
    std::vector<std::vector<double>> modes;       // 每个模态一个全局位移向量
};

// 3D 桁架一致质量矩阵（6 自由度 [u1,v1,w1,u2,v2,w2]），与 2D 约定一致。
inline Eigen::Matrix<double, 6, 6> truss3DConsistentMassMatrix(double rhoA, double L) {
    const double m = rhoA * L;
    const double c = m / 6.0;
    Eigen::Matrix<double, 6, 6> Me = Eigen::Matrix<double, 6, 6>::Zero();
    for (int d : {0, 1, 2}) {
        Me(d, d) = 2.0 * c; Me(d, d + 3) = c;
        Me(d + 3, d) = c; Me(d + 3, d + 3) = 2.0 * c;
    }
    return Me;
}

// 未施加 Dirichlet 的刚度矩阵（用于模态/屈曲），与 assembleModel3D 的 K0 一致，
// 但不做零刚度诊断——模态分析自行丢弃零刚度/无质量自由度。
// allowBeamReleases=true 仅供模态/屈曲入口使用：BEAM 释放按静力凝聚后装配；
// 默认 false 保留其他高级路径（非线性、稳定路径、索力优化等）的显式拒绝。
inline SparseMat3D assembleStiffness3D(const Model3D& m, DofMap3D& dm,
                                       bool allowBeamReleases = false) {
    dm = buildDofMap3D(m);
    validateBeamReleases3D(m);
    if (!allowBeamReleases)
        for (const auto& e : m.elements)
            if (!e.releases.empty())
                throw std::runtime_error(
                    "三维非线性/稳定等高级共用刚度路径暂不支持梁端释放（*RELEASE）；"
                    "模态/屈曲通过各自入口支持释放");
    const int nd = dm.nDofs;
    std::vector<Eigen::Triplet<double>> trips;
    for (const auto& e : m.elements) {
        if (m.cableTensionOnly && e.type == "CABLE" && m.inactiveCables.count(e.id))
            continue;
        const double Eeff = effectiveModulus3D(m, e);
        const std::vector<int> g = elementGdofs3D(dm, e);
        if (e.type == "SPRING") {
            const double k = e.springK;
            trips.emplace_back(g[0], g[0], k);
            trips.emplace_back(g[1], g[1], k);
            trips.emplace_back(g[0], g[1], -k);
            trips.emplace_back(g[1], g[0], -k);
            continue;
        }
        if (isDiscrete3D(e)) continue;   // MASS / DAMP 不进 K
        if (e.type == "BEAM") {
            DenseMat Ke;
            if (!e.releases.empty() || m.shear3d) {
                const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
                const double L = (p2 - p1).norm();
                Eigen::Matrix<double, 12, 12> Kl =
                    beam3DStiffnessForElement(m, e, Eeff, L);
                if (!e.releases.empty()) {
                    const Eigen::Matrix<double, 12, 1> zero =
                        Eigen::Matrix<double, 12, 1>::Zero();
                    Kl = condenseBeamRelease3D(Kl, zero, e.releases).Kc;
                }
                const auto T = beam3DTransformation(p1, p2);
                Ke = T.transpose() * Kl * T;
            } else {
                BeamElement b;
                b.E = Eeff; b.A = e.A; b.Iy = e.Iy; b.Iz = e.Iz;
                b.J = e.J; b.G = e.G;
                b.x0 = m.nodes.at(e.n1); b.x1 = m.nodes.at(e.n2);
                Ke = b.stiffness();
            }
            const double scale = std::max(1.0, Ke.cwiseAbs().maxCoeff());
            for (int r = 0; r < 12; ++r)
                for (int c = 0; c < 12; ++c)
                    if (std::abs(Ke(r, c)) > 1e-12 * scale)
                        trips.emplace_back(g[r], g[c], Ke(r, c));
        } else {
            const DenseMat Ke = truss3DStiffness(Eeff, e.A, m.nodes.at(e.n1), m.nodes.at(e.n2));
            const double scale = std::max(1.0, Ke.cwiseAbs().maxCoeff());
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c)
                    if (std::abs(Ke(r, c)) > 1e-12 * scale)
                        trips.emplace_back(g[r], g[c], Ke(r, c));
        }
    }
    // 弹性支承留在刚度里。硬约束不进这张矩阵，由自由自由度筛选去掉。
    for (const auto& c : m.constraints) {
        if (c.k <= 0.0) continue;
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d >= 0) trips.emplace_back(d, d, c.k);
    }
    SparseMat3D K(nd, nd);
    K.setFromTriplets(trips.begin(), trips.end());
    K.makeCompressed();
    return K;
}

// 未施加 Dirichlet 的一致质量矩阵。线质量密度 = dens·A + addmass。
inline SparseMat3D assembleMassMatrix3D(const Model3D& m, const DofMap3D& dm) {
    const int nd = dm.nDofs;
    std::vector<Eigen::Triplet<double>> trips;
    for (const auto& e : m.elements) {
        if (e.type == "MASS") {
            const std::vector<int> g = elementGdofs3D(dm, e);
            for (int d : g) trips.emplace_back(d, d, e.pointMass);
            continue;
        }
        if (e.type == "INERTER") {
            // S2：F_i = b·(a_i−a_j)，故质量阵为 b·[[1,−1],[−1,1]]，
            // 半正定且无自重；静力 K 与阻尼 C 均不参与。
            const std::vector<int> g = elementGdofs3D(dm, e);
            const double b = e.inerterB;
            trips.emplace_back(g[0], g[0], b);
            trips.emplace_back(g[1], g[1], b);
            trips.emplace_back(g[0], g[1], -b);
            trips.emplace_back(g[1], g[0], -b);
            continue;
        }
        if (isDiscrete3D(e)) continue;   // SPRING / DAMP 不进 M
        const double rhoA = e.dens * e.A + e.addmass;
        if (rhoA <= 0.0) continue;
        const std::vector<int> g = elementGdofs3D(dm, e);
        if (e.type == "BEAM") {
            if (!e.releases.empty()) {
                // 与静力凝聚同一变换 C：一致质量 M 做 Guyan 静力凝聚
                // M_c = Cᵀ·M·C，释放局部自由度行列严格为 0；
                // 与刚度、几何刚度使用同一 Krr⁻¹Krf，保证特征问题一致。
                const Vec3 p1 = m.nodes.at(e.n1), p2 = m.nodes.at(e.n2);
                const double L = (p2 - p1).norm();
                Eigen::Matrix<double, 12, 12> Mel;
                if (m.shear3d) {
                    Mel = beam3DTimoshenkoMassMatrix3D(m, e, L);
                } else {
                    BeamElement b;
                    b.E = e.E; b.A = e.A; b.Iy = e.Iy; b.Iz = e.Iz;
                    b.J = e.J; b.G = e.G; b.x0 = p1; b.x1 = p2;
                    Mel = b.consistentMassMatrix(rhoA);
                }
                const double Eeff = effectiveModulus3D(m, e);
                const Eigen::Matrix<double, 12, 12> Kl =
                    beam3DStiffnessForElement(m, e, Eeff, L);
                const Eigen::Matrix<double, 12, 1> zero =
                    Eigen::Matrix<double, 12, 1>::Zero();
                const auto rel = condenseBeamRelease3D(Kl, zero, e.releases);
                const auto C = beamReleaseTransform3D(rel);
                const Eigen::Matrix<double, 12, 12> Mc =
                    C.transpose() * Mel * C;
                const auto T = beam3DTransformation(p1, p2);
                const Eigen::Matrix<double, 12, 12> Me =
                    T.transpose() * Mc * T;
                for (int r = 0; r < 12; ++r)
                    for (int c = 0; c < 12; ++c)
                        if (Me(r, c) != 0.0) trips.emplace_back(g[r], g[c], Me(r, c));
            } else if (m.shear3d) {
                // B3 opt-in：θ 独立插值的线性一致质量（ρA + ρIy/ρIz/ρIx）。
                const double L = (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
                const auto Mel = beam3DTimoshenkoMassMatrix3D(m, e, L);
                const auto T = beam3DTransformation(m.nodes.at(e.n1), m.nodes.at(e.n2));
                const Eigen::Matrix<double, 12, 12> Me = T.transpose() * Mel * T;
                for (int r = 0; r < 12; ++r)
                    for (int c = 0; c < 12; ++c)
                        if (Me(r, c) != 0.0) trips.emplace_back(g[r], g[c], Me(r, c));
            } else {
                BeamElement b;
                b.E = e.E; b.A = e.A; b.Iy = e.Iy; b.Iz = e.Iz; b.J = e.J; b.G = e.G;
                b.x0 = m.nodes.at(e.n1); b.x1 = m.nodes.at(e.n2);
                const DenseMat T = b.transformation();
                const DenseMat Me = T.transpose() * b.consistentMassMatrix(rhoA) * T;
                for (int r = 0; r < 12; ++r)
                    for (int c = 0; c < 12; ++c)
                        if (Me(r, c) != 0.0) trips.emplace_back(g[r], g[c], Me(r, c));
            }
        } else {
            const double L = (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
            const DenseMat Me = truss3DConsistentMassMatrix(rhoA, L);
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c)
                    if (Me(r, c) != 0.0) trips.emplace_back(g[r], g[c], Me(r, c));
        }
    }
    SparseMat3D M(nd, nd);
    M.setFromTriplets(trips.begin(), trips.end());
    M.makeCompressed();
    return M;
}

// S1：单元级阻尼矩阵。只有 DAMP 单元有贡献；模型没有 DAMP 时返回零矩阵，
// 既有 Rayleigh 阻尼链逐位不变。
inline SparseMat3D assembleDampingMatrix3D(const Model3D& m, const DofMap3D& dm) {
    const int nd = dm.nDofs;
    std::vector<Eigen::Triplet<double>> trips;
    for (const auto& e : m.elements) {
        if (e.type != "DAMP") continue;
        const std::vector<int> g = elementGdofs3D(dm, e);
        const double c = e.dampC;
        trips.emplace_back(g[0], g[0], c);
        trips.emplace_back(g[1], g[1], c);
        trips.emplace_back(g[0], g[1], -c);
        trips.emplace_back(g[1], g[0], -c);
    }
    SparseMat3D C(nd, nd);
    C.setFromTriplets(trips.begin(), trips.end());
    C.makeCompressed();
    return C;
}

// 自由自由度：去掉约束 + 零刚度（+ 可选零质量）自由度。
inline std::vector<int> freeDofs3D(const Model3D& m, const DofMap3D& dm,
                                   const SparseMat3D& K, const SparseMat3D* M = nullptr) {
    const int nd = dm.nDofs;
    std::vector<char> isC(nd, 0);
    for (const auto& c : m.constraints) {
        if (c.k > 0.0) continue;   // 弹性支承不是固结，刚度已在 K 里
        const int d = dm.safeDof(c.node, c.dof - 1);
        if (d >= 0) isC[d] = 1;
    }
    std::vector<int> free;
    for (int d = 0; d < nd; ++d) {
        if (isC[d]) continue;
        if (K.coeff(d, d) == 0.0) continue;
        if (M && M->coeff(d, d) == 0.0) continue;
        free.push_back(d);
    }
    return free;
}

// Kt 非空时用这套刚度（成桥态切线，含 Ernst 与几何刚度），不再线弹性装配。
// 切线的索块可能因 ∂T/∂Lh 略不对称，稠密特征问题取对称部分。
inline ModalResult3D computeNaturalFrequencies3D(const Model3D& m, int nModes = 6,
                                                 const SparseMat3D* Kt = nullptr) {
    DofMap3D dm;
    SparseMat3D Kown;
    const SparseMat3D* Kp = Kt;
    if (!Kp) {
        Kown = assembleStiffness3D(m, dm, true);
        Kp = &Kown;
    } else {
        dm = buildDofMap3D(m);
        for (const auto& e : m.elements)
            if (!e.releases.empty())
                throw std::runtime_error(
                    "带梁端释放的模态分析不支持外部切线刚度 Kt");
    }
    const SparseMat3D& K = *Kp;
    const SparseMat3D M = assembleMassMatrix3D(m, dm);
    if (M.nonZeros() == 0)
        throw std::runtime_error("模态分析：全部单元质量为零，请在 *MP 给 DENS（或 *R 给 ADDMASS）");
    const std::vector<int> free = freeDofs3D(m, dm, K, &M);
    const int nf = static_cast<int>(free.size());
    ModalResult3D out;
    if (nf == 0) return out;
    const int n = std::min(nModes, nf);
    constexpr double pi = 3.14159265358979323846;

#ifdef FEM_HAS_SPECTRA
    const SparseModalResult sm = solveSparseModal(K, M, free, dm.nDofs, n);
    if (!sm.eigenvalues.empty()) {
        for (int i = 0; i < static_cast<int>(sm.eigenvalues.size()); ++i) {
            const double lam = sm.eigenvalues[i];
            const double f = (lam > 0.0) ? std::sqrt(lam) / (2.0 * pi) : 0.0;
            out.frequencies.push_back(f);
            out.modes.push_back(sm.modes[i]);
        }
        return out;
    }
    // 回退稠密（Spectra 未收敛或自由度太少）
#endif
    Eigen::MatrixXd Kd(nf, nf), Md(nf, nf);
    for (int a = 0; a < nf; ++a)
        for (int b = 0; b < nf; ++b) {
            Kd(a, b) = 0.5 * (K.coeff(free[a], free[b]) + K.coeff(free[b], free[a]));
            Md(a, b) = M.coeff(free[a], free[b]);
        }
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges(Kd, Md);
    for (int i = 0; i < n; ++i) {
        const double lam = ges.eigenvalues()(i);
        const double f = (lam > 0.0) ? std::sqrt(lam) / (2.0 * pi) : 0.0;
        out.frequencies.push_back(f);
        std::vector<double> mode(dm.nDofs, 0.0);
        for (int a = 0; a < nf; ++a) mode[free[a]] = ges.eigenvectors()(a, i);
        out.modes.push_back(std::move(mode));
    }
    return out;
}

// 竖向弯曲基频：在频率升序的模态里，取梁节点竖向位移占平动能量过半的最低阶。
// 识别不出返回 -1。汽车冲击要用这一阶，不能拿纵向或扭转的最低频率。
inline double verticalBendingFrequency3D(const Model3D& m, const DofMap3D& dm,
                                         const ModalResult3D& modal) {
    std::vector<int> beams;
    for (const auto& e : m.elements) {
        if (e.type != "BEAM" && e.type != "BEAM7") continue;
        beams.push_back(e.n1);
        beams.push_back(e.n2);
    }
    if (beams.empty()) return -1.0;
    for (std::size_t i = 0; i < modal.frequencies.size(); ++i) {
        const double f = modal.frequencies[i];
        if (f <= 0.0) continue;
        const auto& mode = modal.modes[i];
        double w2 = 0.0, uv2 = 0.0;
        for (int nid : beams) {
            const int dw = dm.safeDof(nid, 2);
            const int du = dm.safeDof(nid, 0);
            const int dv = dm.safeDof(nid, 1);
            const double w = (dw >= 0 && dw < static_cast<int>(mode.size())) ? mode[dw] : 0.0;
            const double u = (du >= 0 && du < static_cast<int>(mode.size())) ? mode[du] : 0.0;
            const double v = (dv >= 0 && dv < static_cast<int>(mode.size())) ? mode[dv] : 0.0;
            w2 += w * w;
            uv2 += u * u + v * v;
        }
        if (w2 + uv2 <= 0.0) continue;
        if (w2 / (w2 + uv2) > 0.5) return f;
    }
    return -1.0;
}

// 由参考荷载下的线性位移组装几何刚度 Kg，(K + λ·Kg)·φ = 0 的输入之一。
//
// 两种单元各有各的 Kg，别只装 BEAM：
//   BEAM       —— 一致几何刚度（横向 v/w 与转角的耦合项 + 扭转项），
//                 局部 12×12 经 T 变换到全局；
//   TRUSS/CABLE—— Kg = (N/L)·[[P,-P],[-P,P]]，P = I - n⊗n 是垂直于杆轴
//                 的投影。轴向没有几何刚度（轴向刚度已在 K 里），
//                 只有横向分量随轴力增刚/软化。
// 早期版本只遍历 `e.type == "BEAM"`，于是纯桁架桥的 Kg 恒为零 —— 明明
// 内核有屈曲求解器，桁架却永远报"没有屈曲模态"。现在按实际单元类型补齐。
//
// 轴力 N（受拉为正）统一由参考位移反算。CABLE 在**线性**内核里本来就按
// TRUSS 处理（见 input_format_3d.md「阶段调索」），这里沿用同一物理模型；
// 几何非线性成桥态的切线刚度不走这条路径。BEAM7 的 14 自由度翘曲项没有
// 对应的几何刚度式，显式跳过而不是塞一个 12×12 进去错位。
inline SparseMat3D assembleGeometricStiffness3D(const Model3D& m,
                                                const DofMap3D& dm,
                                                const std::vector<double>& U) {
    auto uget = [&](int nid, int k) -> double {
        const int d = dm.safeDof(nid, k);
        return (d >= 0 && d < static_cast<int>(U.size())) ? U[d] : 0.0;
    };
    std::vector<Eigen::Triplet<double>> trips;
    for (const auto& e : m.elements) {
        const Vec3 d = m.nodes.at(e.n2) - m.nodes.at(e.n1);
        const double L = d.norm();
        if (L <= 0.0) continue;
        const std::vector<int> g = elementGdofs3D(dm, e);
        if (e.type == "BEAM") {
            BeamElement b;
            b.E = e.E; b.A = e.A; b.Iy = e.Iy; b.Iz = e.Iz; b.J = e.J; b.G = e.G;
            b.x0 = m.nodes.at(e.n1); b.x1 = m.nodes.at(e.n2);
            const DenseMat T = b.transformation();
            Eigen::VectorXd ug(12);
            for (int k = 0; k < 6; ++k) {
                ug(k)     = uget(e.n1, k);
                ug(6 + k) = uget(e.n2, k);
            }
            const Eigen::VectorXd ul = T * ug;
            Eigen::Matrix<double, 12, 12> Kg;
            if (!e.releases.empty()) {
                // 几何刚度与刚度/质量用同一释放变换：先按 Krr⁻¹Krf 恢复
                // 释放局部位移，得到物理轴力 N（释放 N 时 N=0），再
                // Kg_c = Cᵀ·Kg(N)·C 投影到自由局部自由度。
                const double Eeff = effectiveModulus3D(m, e);
                const Eigen::Matrix<double, 12, 12> Kl =
                    beam3DStiffnessForElement(m, e, Eeff, L);
                const Eigen::Matrix<double, 12, 1> zero =
                    Eigen::Matrix<double, 12, 1>::Zero();
                const auto rel = condenseBeamRelease3D(Kl, zero, e.releases);
                const int nf = static_cast<int>(rel.freeLocal.size());
                Eigen::VectorXd uf(nf);
                for (int a = 0; a < nf; ++a)
                    uf(a) = ul(rel.freeLocal[static_cast<std::size_t>(a)]);
                const Eigen::VectorXd ur = rel.KrrInv * (-(rel.Krf * uf));
                Eigen::Matrix<double, 12, 1> ulFull =
                    Eigen::Matrix<double, 12, 1>::Zero();
                for (int a = 0; a < nf; ++a)
                    ulFull(rel.freeLocal[static_cast<std::size_t>(a)]) = uf(a);
                for (int a = 0; a < static_cast<int>(rel.relLocal.size()); ++a)
                    ulFull(rel.relLocal[static_cast<std::size_t>(a)]) = ur(a);
                const double N = e.E * e.A / L * (ulFull(6) - ulFull(0));
                const auto C = beamReleaseTransform3D(rel);
                const Eigen::Matrix<double, 12, 12> Kgl = b.geometricStiffness(N);
                Kg = T.transpose() * (C.transpose() * Kgl * C) * T;
            } else {
                const double N = e.E * e.A / L * (ul(6) - ul(0));
                Kg = T.transpose() * b.geometricStiffness(N) * T;
            }
            for (int r = 0; r < 12; ++r)
                for (int c = 0; c < 12; ++c)
                    if (Kg(r, c) != 0.0) trips.emplace_back(g[r], g[c], Kg(r, c));
        } else if (g.size() == 6) {
            const Vec3 n = d / L;
            const Vec3 u1(uget(e.n1, 0), uget(e.n1, 1), uget(e.n1, 2));
            const Vec3 u2(uget(e.n2, 0), uget(e.n2, 1), uget(e.n2, 2));
            const double N = e.E * e.A / L * n.dot(u2 - u1);
            const Mat3 P = Mat3::Identity() - n * n.transpose();
            const Mat3 K = (N / L) * P;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) {
                    const double v = K(r, c);
                    if (v == 0.0) continue;
                    trips.emplace_back(g[r], g[c], v);
                    trips.emplace_back(g[r], g[c + 3], -v);
                    trips.emplace_back(g[r + 3], g[c], -v);
                    trips.emplace_back(g[r + 3], g[c + 3], v);
                }
        }
    }
    SparseMat3D Kg(dm.nDofs, dm.nDofs);
    Kg.setFromTriplets(trips.begin(), trips.end());
    Kg.makeCompressed();
    return Kg;
}

// 屈曲结果 + **诊断**。λ 为空时不能一律叫"求解失败"：三跨连续梁格在
// 竖向均布荷载下几乎没有轴力，Kg 里没有受压软化项，本来就不存在压屈模态。
// 把 Kg 的非零元数、是否存在受压对角、自由自由度数一并带出去，下游才能
// 区分「物理上无压杆」和「有压杆却没算出来」这两件完全不同的事。
struct BucklingResult3D {
    std::vector<double> factors;
    int kgNonZeros = 0;
    int nFree = 0;
    bool choleskyOk = true;
    bool compression = false;   // Kg 对角存在负值（有单元受压软化）
};

inline BucklingResult3D computeBucklingResult3D(const Model3D& m, int nModes = 3) {
    BucklingResult3D res;
    const std::vector<double> U = solveModel3D(m);   // 参考荷载下的线性位移
    DofMap3D dm;
    const SparseMat3D K = assembleStiffness3D(m, dm, true);
    const SparseMat3D Ksg = assembleGeometricStiffness3D(m, dm, U);
    res.kgNonZeros = static_cast<int>(Ksg.nonZeros());
    for (int k = 0; k < Ksg.outerSize(); ++k)
        for (SparseMat3D::InnerIterator it(Ksg, k); it; ++it)
            if (it.row() == it.col() && it.value() < -1e-12) res.compression = true;

    const std::vector<int> free = freeDofs3D(m, dm, K);
    res.nFree = static_cast<int>(free.size());
    const int nf = res.nFree;

    // Kg 恒为零（例如连续梁格只受竖向荷载、没有轴力）时 (K+λKg) 恒正定，
    // 不可能有屈曲模态。早退也避免稀疏求解无解后掉进 nf³ 的稠密回退。
    if (res.kgNonZeros == 0) return res;
    if (nf == 0) return res;

#ifdef FEM_HAS_SPECTRA
    const std::vector<double> sp = solveSparseBuckling(K, Ksg, free, dm.nDofs, nModes);
    if (!sp.empty()) {
        res.factors = sp;
        return res;
    }
    // 稀疏求解失败/未收敛时回退稠密
#endif

    Eigen::MatrixXd Kd(nf, nf), Kgd(nf, nf);
    for (int a = 0; a < nf; ++a)
        for (int b = 0; b < nf; ++b) {
            Kd(a, b) = K.coeff(free[a], free[b]);
            Kgd(a, b) = Ksg.coeff(free[a], free[b]);
        }
    // (K + λ·Kg)·φ = 0 → A = L^{-1}·Kg·L^{-T}，λ = -1/μ（μ<0 为屈曲模态）。
    Eigen::LLT<Eigen::MatrixXd> llt(Kd);
    if (llt.info() != Eigen::Success) {
        res.choleskyOk = false;
        return res;
    }
    const Eigen::MatrixXd L = llt.matrixL();
    const Eigen::MatrixXd Linv = L.inverse();
    const Eigen::MatrixXd A = Linv * Kgd * Linv.transpose();
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> ses(A);
    const int n = std::min(nModes, nf);
    std::vector<double> mu;
    for (int i = 0; i < ses.eigenvalues().size() && static_cast<int>(mu.size()) < n; ++i) {
        const double mval = ses.eigenvalues()(i);
        if (mval < -1e-14 && std::isfinite(mval)) mu.push_back(mval);
    }
    for (double mval : mu) res.factors.push_back(-1.0 / mval);
    return res;
}

// 旧接口保持不变：example_3d_modal / modal_bench 只关心 λ 序列。
inline std::vector<double> computeBucklingFactors3D(const Model3D& m, int nModes = 3) {
    return computeBucklingResult3D(m, nModes).factors;
}

} // namespace fem
