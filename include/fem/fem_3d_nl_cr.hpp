// ============================================================
// fem_3d_nl_cr.hpp —— CR 单元基础：有限旋转工具 / CR 梁单元状态 / 解析一致切线 /
// 缆索垂度 / 单元级内力与一致切线 / 纤维梁局部本构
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

constexpr double CR_PI = 3.14159265358979323846;


// ==================== 有限旋转工具 ====================

// 反对称矩阵：S(a)·v ≡ a × v
inline Eigen::Matrix3d skew3(const Vec3& v) {
    Eigen::Matrix3d S;
    S << 0.0, -v.z(), v.y(),
         v.z(), 0.0, -v.x(),
         -v.y(), v.x(), 0.0;
    return S;
}

// vee 算子：反对称矩阵 → 轴向量（vee(S(a)) = a）
inline Vec3 vee3(const Eigen::Matrix3d& S) {
    return 0.5 * Vec3(S(2, 1) - S(1, 2),
                      S(0, 2) - S(2, 0),
                      S(1, 0) - S(0, 1));
}

// 旋转向量 → 旋转矩阵（Rodrigues；小角度走级数避免除零）
inline Eigen::Matrix3d expMapRot(const Vec3& psi) {
    const double th = psi.norm();
    const Eigen::Matrix3d I3 = Eigen::Matrix3d::Identity();
    if (th < 1e-8) {
        const Eigen::Matrix3d S = skew3(psi);
        return I3 + S + 0.5 * S * S;      // 保留二阶项，误差 O(th³)
    }
    const Vec3 a = psi / th;
    const double c = std::cos(th), s = std::sin(th);
    return c * I3 + (1.0 - c) * (a * a.transpose()) + s * skew3(a);
}

// 旋转矩阵 → 旋转向量（含 θ→0 与 θ→π 两端的稳定处理）
//
// 关键：必须用 atan2(sinθ, cosθ) 求转角，**不能用 acos(cosθ)**。
// acos 在 θ→0 时条件数发散：c = 1 - θ²/2 在双精度下的 1e-16 舍入，
// 会被 √(2ε) 放大成 1e-8 量级的转角误差。CR 单元的局部转角正是小量，
// 这个放大效应曾让单元级差分切线的相对误差达到 1e-5（见 test_3d_nl）。
// atan2 在两端都良态：θ→0 时 ≈ 输入本身，θ→π/2 时也无放大。
inline Vec3 logMapRot(const Eigen::Matrix3d& R) {
    const Vec3 w = vee3(R - R.transpose());        // = 2 sinθ · a
    const double sn2 = 0.5 * w.norm();             // = |sinθ|
    const double c = 0.5 * (R.trace() - 1.0);      // = cosθ
    if (sn2 > 1e-12) {
        const double th = std::atan2(sn2, c);      // ∈ (0, π)，两端良态
        return (th / (2.0 * sn2)) * w;             // = θ · a
    }
    if (c > 0.0) return 0.5 * w;                   // θ ≈ 0：sinθ ≈ θ
    // θ ≈ π：sinθ ≈ 0，轴由 a aᵀ = (R + I)/2 恢复（取模最大的那一列）
    const Eigen::Matrix3d B = R + Eigen::Matrix3d::Identity();
    int col = 0;
    double best = -1.0;
    for (int j = 0; j < 3; ++j) {
        const double nrm = B.col(j).norm();
        if (nrm > best) { best = nrm; col = j; }
    }
    Vec3 a = B.col(col);
    if (a.norm() < 1e-12) return Vec3::Zero();
    a.normalize();
    // 注：θ 恰为 π 时轴的符号不可辨识。CR 单元局部转角是小量，正常不进入此分支。
    return CR_PI * a;
}

// 对数映射的**左** Jacobian 逆：δR = S(v)R  ⇒  δt = J_l⁻¹(t)·v
//
//      J_l⁻¹(t) = I - ½S(t) + (1/θ² - (1+cosθ)/(2θ·sinθ))·S(t)²
//
// 符号必须是 **-½S(t)**（左扰动）：本内核的节点转角按**空间增量**约定施加
// （T = expMap(ψ)·E0），扰动在左侧，对应 J_l。数值验证见 test_3d_nl 的
// "∂d/∂u 与差分一致"用例——这里若取 +½S(t) 会立刻被它抓出来。
// θ→0 用级数（1/12 + θ²/720），θ→π 取极限值 1/θ²（CR 局部转角不会到 π）。
inline Eigen::Matrix3d logMapLeftJacInv(const Vec3& t) {
    const double th2 = t.squaredNorm();
    const double th = std::sqrt(th2);
    const Eigen::Matrix3d St = skew3(t);
    const Eigen::Matrix3d St2 = St * St;
    const Eigen::Matrix3d I3 = Eigen::Matrix3d::Identity();
    // 局部转角是**变形**转角（共转列式已剔除刚体转动），恒为小量，
    // 因此级数阈值取 0.3 rad：c2 = 1/12 + θ²/720 在 θ=0.3 时的下一项
    // θ⁴/30240 ≈ 2.7e-7，相对 c2 只 3e-6，且省掉每单元 2 次 sin/cos。
    if (th < 0.3) return I3 - 0.5 * St + (1.0 / 12.0 + th2 / 720.0) * St2;
    const double sn = std::sin(th);
    const double c2 = (std::abs(sn) < 1e-9)
                          ? 1.0 / th2
                          : 1.0 / th2 - (1.0 + std::cos(th)) / (2.0 * th * sn);
    return I3 - 0.5 * St + c2 * St2;
}

// 对数映射的**右** Jacobian：Exp(ψ + δ) = Exp(ψ)·Exp(J_r(ψ)·δ)
//
//      J_r(t) = I - ((1-cosθ)/θ²)·S(t) + ((θ-sinθ)/θ³)·S(t)²
//
// 用途：节点转角的自由度是旋转向量的**分量**，差分与 Newton 都是直接扰动
// 分量，故 ∂T/∂ψ_j = S(w)·T，其中 w = T·E0ᵀ·J_r(ψ)·e_j —— 左乘向量既不是
// 简单的 e_j，也不是 T·J_r⁻¹e_j（两个都试过：忽略得 1.6e-3 误差，用逆得
// 3.1e-3，用 J_r 本身才降到 1e-9 以内）。见 test_3d_nl 的对照用例。
inline Eigen::Matrix3d logMapRightJac(const Vec3& t) {
    const double th2 = t.squaredNorm();
    const double th = std::sqrt(th2);
    const Eigen::Matrix3d St = skew3(t);
    const Eigen::Matrix3d St2 = St * St;
    const Eigen::Matrix3d I3 = Eigen::Matrix3d::Identity();
    if (th < 0.3) {
        const double c1 = 0.5 - th2 / 24.0;
        const double c2 = 1.0 / 6.0 - th2 / 120.0;
        return I3 - c1 * St + c2 * St2;
    }
    const double c1 = (1.0 - std::cos(th)) / th2;
    const double c2 = (th - std::sin(th)) / (th2 * th);
    return I3 - c1 * St + c2 * St2;
}

// 单元参考三元组：与线性内核 beam3DTransformation 内部的 R 完全一致
// （列 = 局部轴在全局坐标下的方向），保证退化到线性时两条路径逐位一致。
inline Eigen::Matrix3d beamRefTriad(const Vec3& p1, const Vec3& p2) {
    Vec3 ex = p2 - p1;
    const double L = std::max(ex.norm(), 1e-12);
    ex /= L;
    Vec3 ez(0.0, 0.0, 1.0);
    if (std::abs(ex.dot(ez)) > 0.999) ez = Vec3(0.0, 1.0, 0.0);
    Vec3 ey = ez.cross(ex); ey.normalize();
    ez = ex.cross(ey); ez.normalize();
    Eigen::Matrix3d R;
    R.col(0) = ex; R.col(1) = ey; R.col(2) = ez;
    return R;
}

// ==================== CR 梁单元状态 ====================

struct CRBeamState {
    Vec3 e1 = Vec3::Zero();                                 // 当前弦方向
    double Ln = 0.0;                                        // 当前弦长
    Eigen::Matrix3d Rr = Eigen::Matrix3d::Identity();       // 刚体三元组
    Eigen::Matrix<double, 12, 12> B = Eigen::Matrix<double, 12, 12>::Zero();
    Eigen::Matrix<double, 12, 1> d = Eigen::Matrix<double, 12, 1>::Zero();
    Eigen::Matrix<double, 12, 1> q = Eigen::Matrix<double, 12, 1>::Zero();
    Eigen::Matrix<double, 12, 1> f = Eigen::Matrix<double, 12, 1>::Zero();
};

// 由「当前节点位置 + 当前节点三元组 + 参考长度 + 局部刚度」算出 CR 状态。
inline CRBeamState crBeamState(const Vec3& p1c, const Vec3& p2c,
                               const Eigen::Matrix3d& T1, const Eigen::Matrix3d& T2,
                               double L0,
                               const Eigen::Matrix<double, 12, 12>& Kl) {
    CRBeamState st;

    // ---- 当前弦 ----
    const Vec3 l = p2c - p1c;
    st.Ln = std::max(l.norm(), 1e-12);
    st.e1 = l / st.Ln;

    // ---- 刚体三元组（平分向量法）----
    const Vec3 qv = 0.5 * (T1.col(1) + T2.col(1));
    Vec3 e2 = qv - st.e1 * qv.dot(st.e1);
    if (e2.norm() < 1e-8) {                       // 退化：平分向量与弦共线
        Vec3 gz(0.0, 0.0, 1.0);
        if (std::abs(st.e1.dot(gz)) > 0.999) gz = Vec3(0.0, 1.0, 0.0);
        e2 = gz - st.e1 * gz.dot(st.e1);
    }
    e2.normalize();
    const Vec3 e3 = st.e1.cross(e2);
    st.Rr.col(0) = st.e1; st.Rr.col(1) = e2; st.Rr.col(2) = e3;

    // ---- 局部转角（节点三元组相对刚体系）----
    const Vec3 t1 = logMapRot(st.Rr.transpose() * T1);
    const Vec3 t2 = logMapRot(st.Rr.transpose() * T2);

    // ---- 局部变形自由度（12）；横向平动恒为 0，节点 2 只有轴向伸长 ----
    st.d.setZero();
    st.d[3] = t1.x(); st.d[4] = t1.y(); st.d[5] = t1.z();
    st.d[6] = st.Ln - L0;
    st.d[9] = t2.x(); st.d[10] = t2.y(); st.d[11] = t2.z();

    // ---- 局部内力 ----
    st.q = Kl * st.d;

    // ---- B 矩阵（∂d_l/∂d_g，列序 [u1 θ1 u2 θ2]）----
    const Eigen::Matrix3d I3 = Eigen::Matrix3d::Identity();
    const Eigen::Matrix3d Rt = st.Rr.transpose();
    const Eigen::Matrix3d A = (Rt * skew3(st.e1)) / st.Ln;      // 平动 → 局部转角
    const Eigen::Matrix3d H = 0.5 * (st.e1 * st.e1.transpose());
    const Eigen::Matrix3d K11 = Rt * (I3 - H);
    const Eigen::Matrix3d K12 = -(Rt * H);

    st.B.setZero();
    st.B.block<3, 3>(3, 0) = A;
    st.B.block<3, 3>(3, 3) = K11;
    st.B.block<3, 3>(3, 6) = -A;
    st.B.block<3, 3>(3, 9) = K12;
    st.B.block<1, 3>(6, 0) = -st.e1.transpose();
    st.B.block<1, 3>(6, 6) = st.e1.transpose();
    st.B.block<3, 3>(9, 0) = A;
    st.B.block<3, 3>(9, 3) = K12;
    st.B.block<3, 3>(9, 6) = -A;
    st.B.block<3, 3>(9, 9) = K11;

    // ---- 全局内力（虚功共轭：f = Bᵀ q）----
    st.f = st.B.transpose() * st.q;
    return st;
}

// ==================== 解析一致切线（CR 梁）====================
//
// 单元级微基准（bench/nl_bench）实测：差分切线要把单元成本放大 26.7 倍，
// 占单元总耗时的 96%（每单元 2n 次内力评估，每次含 4 个超越函数）。
// 这里给出解析式，把切线成本压到「1 次内力评估 + O(n³) 矩阵运算」。
//
// 把 B 的三个块代入 f = Bᵀq，按 [p1 ψ1 p2 ψ2] 分块展开，得显式结构
// （记 w = q_t1 + q_t2，H = ½e1e1ᵀ，q_ax = q[6]；Rr 只以**左乘**出现，
//  故 f 对 Rr 是线性的，对 Rr 的全部依赖可以收进一个刚体自旋 ω）：
//     f_p1 = -S(e1)·Rr·w/Ln - e1·q_ax
//     f_ψ1 = Rr·[(I-H)q_t1 - H q_t2]
//     f_p2 = -f_p1
//     f_ψ2 = Rr·[-H q_t1 + (I-H)q_t2]
// 于是 δf = Bᵀ·Kl·Bd（材料项）+ ∂f/∂(e1,ω,δq,δLn)（几何项），
// 其中 Bd = ∂d/∂u 是局部变形的精确导数（含对数映射的 Jacobian）。
//
// ω 的三个分量：δe1 = ω×e1 给出垂直于 e1 的两个；第三个由
//     ω·e1 = δe2·e3,   e2 = P·qv/|P·qv|,  P = I - e1e1ᵀ
// 补上（δe2 的 e1 分量对真旋转是冗余的，不必用）。
//
// 退化情形（平分向量与弦共线，nQ→0）与 crBeamState 的兜底分支同源，
// 此时 ω 无定义，返回 false 由调用方退回差分。

// 刚体三元组的自旋 ω（δRr = S(ω)Rr）
inline Vec3 crRigidSpin(const CRBeamState& st, const Vec3& qv, double nQ,
                        const Vec3& de1, const Vec3& dqv) {
    const Vec3 e3 = st.Rr.col(2);
    const double e1qv = st.e1.dot(qv);
    const double wa = (dqv.dot(e3) - de1.dot(e3) * e1qv) / std::max(nQ, 1e-12);
    return st.e1.cross(de1) + wa * st.e1;
}

// 单元切向的运动学辅助量（避免重复算 qv / P / Jacobian）
struct CRTangentKin {
    Vec3 e1 = Vec3::Zero();
    Vec3 qv = Vec3::Zero();
    double nQ = 0.0;
    double Ln = 0.0;
    Eigen::Matrix3d P = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d Rt = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d J1 = Eigen::Matrix3d::Identity();    // 左 Jacobian 逆 @ t1
    Eigen::Matrix3d J2 = Eigen::Matrix3d::Identity();    // 左 Jacobian 逆 @ t2
    Eigen::Matrix3d Jp1 = Eigen::Matrix3d::Identity();   // 右 Jacobian @ ψ1
    Eigen::Matrix3d Jp2 = Eigen::Matrix3d::Identity();   // 右 Jacobian @ ψ2
    // 分量扰动 ψ_j += h 对应的**等效空间转角向量** w = T·E0ᵀ·J_r(ψ)e_j
    // （T = exp(ψ)E0 ⇒ ∂T/∂ψ_j = S(w)T）。参考态下 w = e_j，退回常规形式。
    Eigen::Matrix3d W1 = Eigen::Matrix3d::Identity();
    Eigen::Matrix3d W2 = Eigen::Matrix3d::Identity();
};

inline bool crTangentKin(const CRBeamState& st, const Eigen::Matrix3d& T1,
                         const Eigen::Matrix3d& T2, const Eigen::Matrix3d& E0,
                         const Vec3& psi1, const Vec3& psi2, CRTangentKin& k) {
    k.e1 = st.e1;
    k.Ln = st.Ln;
    k.qv = 0.5 * (T1.col(1) + T2.col(1));
    k.nQ = (k.qv - k.e1 * k.e1.dot(k.qv)).norm();
    if (k.nQ < 1e-8) return false;              // 与 crBeamState 退化分支一致
    k.P = Eigen::Matrix3d::Identity() - k.e1 * k.e1.transpose();
    k.Rt = st.Rr.transpose();
    k.J1 = logMapLeftJacInv(st.d.segment<3>(3));
    k.J2 = logMapLeftJacInv(st.d.segment<3>(9));
    k.Jp1 = logMapRightJac(psi1);
    k.Jp2 = logMapRightJac(psi2);
    k.W1 = T1 * (E0.transpose() * k.Jp1);
    k.W2 = T2 * (E0.transpose() * k.Jp2);
    return true;
}

// 第 j 个全局自由度方向上的局部运动学增量（de1, ω, δLn 与 δd）。
// 转角方向上的 δψ_j 先换算成"等效空间转角向量" T·J_r⁻¹(ψ)e_j 再往下传。
inline void crTangentDir(const CRBeamState& st, const CRTangentKin& k,
                         const Eigen::Matrix3d& T1, const Eigen::Matrix3d& T2,
                         int j, Vec3& de1, Vec3& om, double& dLn,
                         Eigen::Matrix<double, 12, 1>& dd) {
    de1.setZero(); om.setZero(); dLn = 0.0;
    dd.setZero();
    Vec3 dp1 = Vec3::Zero(), dp2 = Vec3::Zero(), dqv = Vec3::Zero();
    if (j < 3)            { de1 = -k.P.col(j) / k.Ln;          dLn = -k.e1[j]; }
    else if (j < 6)       { dp1 = k.W1.col(j - 3);
                            dqv = -0.5 * T1.col(1).cross(dp1); }
    else if (j < 9)       { de1 = k.P.col(j - 6) / k.Ln;       dLn = k.e1[j - 6]; }
    else                  { dp2 = k.W2.col(j - 9);
                            dqv = -0.5 * T2.col(1).cross(dp2); }

    om = crRigidSpin(st, k.qv, k.nQ, de1, dqv);
    dd.segment<3>(3) = k.J1 * (k.Rt * (dp1 - om));
    dd[6] = dLn;
    dd.segment<3>(9) = k.J2 * (k.Rt * (dp2 - om));
}

// ∂d/∂u 的解析式（12×12；行 = 局部自由度 d，列 = [u1 θ1 u2 θ2]）
inline bool crBeamLocalDerivative(const CRBeamState& st, const Eigen::Matrix3d& T1,
                                  const Eigen::Matrix3d& T2, const Eigen::Matrix3d& E0,
                                  const Vec3& psi1, const Vec3& psi2,
                                  Eigen::Matrix<double, 12, 12>& Bd) {
    CRTangentKin k;
    if (!crTangentKin(st, T1, T2, E0, psi1, psi2, k)) return false;
    Bd.setZero();
    Bd.block<1, 3>(6, 0) = -k.e1.transpose();
    Bd.block<1, 3>(6, 6) = k.e1.transpose();
    for (int j = 0; j < 12; ++j) {
        Vec3 de1, om;
        double dLn;
        Eigen::Matrix<double, 12, 1> dd;
        crTangentDir(st, k, T1, T2, j, de1, om, dLn, dd);
        Bd.col(j) = dd;
    }
    return true;
}

// 解析一致切线 K = Bᵀ·Kl·Bd + K_g（12×12）。退化时返回 false。
// Kg/Bd 非空时一并输出（BEAM7 的 14 维组装要用）。
inline bool crBeamTangent12(const CRBeamState& st, const Eigen::Matrix3d& T1,
                            const Eigen::Matrix3d& T2, const Eigen::Matrix3d& E0,
                            const Vec3& psi1, const Vec3& psi2,
                            const Eigen::Matrix<double, 12, 12>& Kl,
                            const Eigen::Matrix<double, 12, 1>& q,
                            Eigen::Matrix<double, 12, 12>& K,
                            Eigen::Matrix<double, 12, 12>* KgOut = nullptr,
                            Eigen::Matrix<double, 12, 12>* BdOut = nullptr) {
    CRTangentKin k;
    if (!crTangentKin(st, T1, T2, E0, psi1, psi2, k)) return false;

    // 几何项用到的常量（一次算好，逐方向复用）
    const Vec3 qa = q.segment<3>(3), qb = q.segment<3>(9);
    const Vec3 w = qa + qb;
    const double qax = q[6];
    const Eigen::Matrix3d H = 0.5 * (k.e1 * k.e1.transpose());
    const Vec3 Rw = st.Rr * w;
    // f_ψ1 = Rr·q_t1 - H·Rr·w，f_ψ2 = Rr·q_t2 - H·Rr·w
    // 注意 (I-H) 与 Rr **不可交换**：(I-H)Rr·q_t1 ≠ Rr·(I-H)·q_t1。
    // （第一版按 Rr(I-H)q_t1 写，旋转块误差 13%，被"固定 q 只扰动 B"的
    //   数值校验抓出来——平动块因为 Rr 直接乘向量而恰好正确。）
    const Vec3 y1 = st.Rr * qa;
    const Vec3 y2 = st.Rr * qb;

    K.setZero();
    Eigen::Matrix<double, 12, 12> Kg = Eigen::Matrix<double, 12, 12>::Zero();
    Eigen::Matrix<double, 12, 12> Bd = Eigen::Matrix<double, 12, 12>::Zero();
    Bd.block<1, 3>(6, 0) = -k.e1.transpose();
    Bd.block<1, 3>(6, 6) = k.e1.transpose();

    for (int j = 0; j < 12; ++j) {
        Vec3 de1, om;
        double dLn;
        Eigen::Matrix<double, 12, 1> dd;
        crTangentDir(st, k, T1, T2, j, de1, om, dLn, dd);
        Bd.col(j) = dd;

        // ---- 几何项：显式结构对 (e1, ω, δLn) 求导 ----
        // 注意：**不能**把 ∂f/∂q·δq 的项放进来——那部分正是材料项 Bᵀ·Kl·Bd
        // 已经覆盖的内容（f = Bᵀq 对 u 的全导 = Bᵀ Kl Bd + (∂Bᵀ/∂u)q），
        // 重复计入会让切线正好放大近 2 倍（第一版就踩了这个坑）。
        // 这里只保留 B 显式依赖 e1 与 Rr 的项。
        // δH 作用在 Rr·w 上（不是 w 上）
        const Vec3 dHRw = 0.5 * ((de1.dot(Rw)) * k.e1 + (k.e1.dot(Rw)) * de1);
        const Vec3 hTerm = H * (om.cross(Rw));

        // f_p1 及其负 = f_p2
        const Vec3 dfp1 = Rw.cross(de1) / k.Ln
                        + k.e1.cross(Rw.cross(om)) / k.Ln
                        + (k.e1.cross(Rw)) * (dLn / (k.Ln * k.Ln))
                        - de1 * qax;
        Kg.block<3, 1>(0, j) += dfp1;
        Kg.block<3, 1>(6, j) -= dfp1;

        // f_ψ1 / f_ψ2：δ(Rr q) = -（Rr q)×ω，δH·Rw，以及 -H·δ(Rr w)
        Kg.block<3, 1>(3, j) = -(y1.cross(om)) - dHRw - hTerm;
        Kg.block<3, 1>(9, j) = -(y2.cross(om)) - dHRw - hTerm;
    }
    // ---- 材料项一次性成块：Bᵀ·Kl·Bd ----
    // 逐列做两个 12×1 的矩阵-向量乘（每列 288 次乘加，SIMD 利用率极低）会
    // 吃掉大半时间；改成两次 12×12 整块乘（Eigen 走分块 + 向量化）快得多。
    const Eigen::Matrix<double, 12, 12> Km = st.B.transpose() * (Kl * Bd);
    K = Km + Kg;
    // 对称化：f = Bᵀq 中 B ≠ ∂d/∂u（B 是一阶近似），故严格 Jacobian 微不对称；
    // 与旧差分路径保持一致（那边也做了对称化，LDLT 只取三角）。
    K = 0.5 * (K + K.transpose());
    if (KgOut) *KgOut = Kg;
    if (BdOut) *BdOut = Bd;
    return true;
}

// ==================== 缆索垂度（sag）====================
//
// 力-伸长关系与它的反解（cableTensionFromChord）现在放在 fem_3d.hpp 里，
// 因为**线性施工阶段调索也要用它**：施工阶段把"目标索力"翻译成"无应力
// 索长"，成桥态找形再把这个 L0 交给非线性求解——两边必须是同一个式子，
// 否则阶段索力与成桥态索力没法互相对账。本文件通过 #include "fem_3d.hpp"
// 直接使用，不再重复定义。

// Ernst 等效弹性模量（= 上述力-伸长关系的切线 dT/dLn·L0/A，与内力严格共轭）
inline double cableErnstModulus(double E, double A, double w, double Lh, double T,
                                double L0 = 0.0) {
    if (w <= 0.0 || Lh <= 1e-12 || T <= 0.0) return E;
    const double Lr = (L0 > 0.0) ? L0 : Lh;      // 未给 L0 时退化为标准 Ernst 式
    return E / (1.0 + w * w * Lh * Lh * Lh * E * A / (12.0 * T * T * T * Lr));
}

// ==================== 单元级内力 / 一致切线 ====================

// 单元位移自由度数：BEAM=12，BEAM7=14，其余（TRUSS/CABLE/STRUT）=6
inline int crElemDofs(const std::string& type) {
    if (type == "BEAM") return 12;
    if (type == "BEAM7") return 14;
    return 6;
}

// 单元内部数据（由参考构形预先算好，迭代中不变）
struct CRElemData {
    int id = 0;
    std::string type;
    int n = 6;
    std::vector<int> gdofs;
    Vec3 p1 = Vec3::Zero(), p2 = Vec3::Zero();
    Eigen::Matrix3d E0 = Eigen::Matrix3d::Identity();
    double Eeff = 0.0, A = 0.0, Iy = 0.0, Iz = 0.0, J = 0.0, G = 0.0, Iw = 0.0;
    double L0 = 0.0;              // 无应力长度
    double w = 0.0;               // 缆索单位长度重量 N/m（>0 启用垂度效应）
    double istrnEff = 0.0;        // 初应变（含收缩）
    // B5 共转链无应力曲率 1/m（默认 0 = 现行为）。与线性链
    // fem_3d.hpp::Element3D::k0y/k0z 同源；只接受 BEAM，Eeff 已含 χφ。
    double k0y = 0.0, k0z = 0.0;
    Eigen::Matrix<double, 12, 12> Kl12 = Eigen::Matrix<double, 12, 12>::Zero();
    Eigen::Matrix<double, 14, 14> Kl14 = Eigen::Matrix<double, 14, 14>::Zero();

    // ---- 第二十一次力学③：材料非线性纤维本构（opt-in，格式逐位不变）----
    // enabled=false（默认）时 crElementInternal 完全走原 Kl12*d（线弹性），
    // 与力学①/②与全部既有冻结证据逐位一致。enabled=true 时梁单元的
    // 轴力 / 双向弯矩改由纤维积分给出，切线用截面 D 矩阵替换。
    struct FiberNlData {
        bool enabled = false;
        std::string kind = "ELASTIC";   // ELASTIC / STEEL / CONCRETE
        double fy = 0.0, ft = 0.0;
        int nfy = 0, nfz = 0;            // 纤维网格（沿 y / z 均分）
        Section sec;                     // 纤维截面（每纤维一个 MaterialModel）
        std::vector<MaterialModel> mats;
        SectionProperties props;         // 由纤维积分的 A / Iy / Iz / 形心
        double Ay = 0.0, Az = 0.0;       // 等效剪切面积（取截面 A，阻尼/剪切项用）
    };
    FiberNlData fibnl;
};

// 组装单元内部数据（参考构形 + 局部刚度 + 徐变/收缩折减）
inline CRElemData crMakeElemData(const Model3D& m, const Element3D& e, const DofMap3D& dm) {
    CRElemData d;
    d.id = e.id;
    d.type = e.type;
    d.n = crElemDofs(e.type);
    d.gdofs = elementGdofs3D(dm, e);
    d.p1 = m.nodes.at(e.n1);
    d.p2 = m.nodes.at(e.n2);
    d.E0 = beamRefTriad(d.p1, d.p2);
    d.Eeff = effectiveModulus3D(m, e);
    d.A = e.A; d.Iy = e.Iy; d.Iz = e.Iz; d.J = e.J; d.G = e.G; d.Iw = e.Iw;
    const double Lg = std::max((d.p2 - d.p1).norm(), 1e-12);
    d.L0 = (e.L0 > 0.0) ? e.L0 : Lg;
    d.w = e.w;
    // 规范折线温度梯度：等效为轴向初始应变 + 绕局部 y 的初始曲率。
    // 这只改初始变形项，不动共转列式的刚度/几何非线性；静定自由变形时
    // 内力自动为零，支点约束时产生对应热反力。
    const ThermalProfileStrain3D th = thermalProfileStrain3D(m, e);
    d.k0y = e.k0y + th.k0y;
    d.k0z = e.k0z;
    if ((d.k0y != 0.0 || d.k0z != 0.0) && e.type != "BEAM")
        throw std::runtime_error("共转列式无应力曲率 K0Y/K0Z 只支持 BEAM 单元");
    // 正的收缩应变与正的初应变相反：初应变伸长，收缩缩短。
    // 阶段循环把模型收缩写进 e.ecs，且 mc.shrinkageEcs 保持 0，避免两个字段各算一遍。
    d.istrnEff = e.istrn - m.shrinkageEcs - e.ecs + th.strain;
    if (d.n == 12 || d.n == 14) {
        // B3 opt-in：SHEAR3D=1 时同一份 Kl12 换成 Timoshenko，共转链无需另写本构。
        d.Kl12 = beam3DStiffnessForElement(m, e, d.Eeff, Lg);
    }
    if (d.n == 14) {
        d.Kl14 = beam7LocalStiffness(d.Eeff, e.A, e.Iy, e.Iz, e.J, e.G, e.Iw, Lg);
    }

    // ---- 第二十一次力学③：构造 opt-in 纤维截面 ----
    // 只在 BEAM（12 自由度）且 matKind 明确并要求材料非线性时构造；
    // ELASTIC / 轴向单元 / BEAM7 一律不构造，逐位走原路径。
    if ((e.type == "BEAM") &&
        (e.matKind == "STEEL" || e.matKind == "CONCRETE") &&
        d.A > 0.0 && d.Iy > 0.0 && d.Iz > 0.0) {
        auto& fn = d.fibnl;
        fn.enabled = true;
        fn.kind = e.matKind;
        fn.fy = e.matFy;
        fn.ft = e.matFt;
        fn.nfy = (e.matNfy > 0) ? e.matNfy : 8;
        fn.nfz = (e.matNfz > 0) ? e.matNfz : 4;
        // 用矩形等效离散：高 h = sqrt(12·Iz/A)，宽 b = sqrt(12·Iy/A)。
        // 纤维位置/面积取 nfy×nfz 点 Gauss-Legendre 规则（非等分中点）：
        // Gauss 对 y²/z² 二阶多项式精确积分 ⇒ 离散 A/Iy/Iz 与解析矩形
        // 逐位一致，未屈服时 sectionResponse 与 Kl12 的 EA/EIz/EIy 完全对齐
        // （中点离散会有 O(1/n²) 误差：8×4 网格下 Iz 偏 1.6%）。
        const double h = std::sqrt(12.0 * d.Iz / d.A);
        const double b = std::sqrt(12.0 * d.Iy / d.A);
        const auto ry = gaussLegendreRule(fn.nfy);
        const auto rz = gaussLegendreRule(fn.nfz);
        const double halfA = 0.25 * h * b;   // Σwy·Σwz=4 ⇒ Σf.area = h*b = A
        fn.mats.clear();
        MaterialModel mm;
        mm.E = d.Eeff; mm.kind = fn.kind; mm.fy = fn.fy; mm.ft = fn.ft;
        fn.mats.push_back(mm);            // mat=0 → 唯一材料
        fn.sec.fibers.clear();
        fn.sec.Eref = d.Eeff;
        for (const auto& gy : ry) {
            const double y = 0.5 * h * gy.first;
            for (const auto& gz : rz) {
                const double z = 0.5 * b * gz.first;
                Fiber f;
                f.y = y; f.z = z;
                f.area = halfA * gy.second * gz.second;
                f.E = d.Eeff;
                // hy/hz 仍按等分网格半宽给出（仅用于 sectionProperties 的
                // 上下缘包络，不影响积分；Gauss 点本身不代表等分单元）。
                f.hy = 0.5 * h / fn.nfy; f.hz = 0.5 * b / fn.nfz;
                f.mat = 0;
                fn.sec.fibers.push_back(f);
            }
        }
        fn.props = computeSectionProperties(fn.sec.fibers);
        fn.Ay = fn.Az = d.A;
    }
    if ((d.k0y != 0.0 || d.k0z != 0.0) && d.fibnl.enabled)
        throw std::runtime_error("共转列式暂不支持无应力曲率 K0 与材料非线性纤维梁组合");
    return d;
}

// ==================== 第二十一次力学③：纤维梁局部本构 ====================
//
// 由 CR 局部**有效**变形 deff（12 维）算纤维梁局部端力 q。
// deff 已扣除初应变对应的长度：deff[6] = st.d[6] − istrnEff·L0，
// 与线弹性路径 `q = Kl12·(st.d − d0)`（d0[6]=istrnEff·L0）严格同源。
// Lref 取参考构形弦长 |p2−p1|，与 crMakeElemData 构造 Kl12 用的长度一致，
// 保证材料处于弹性段时纤维内力与 Kl12·deff 逐位对齐。
//
// 映射（梁轴 x，ξ=x/L，v 沿局部 y 绕 z 弯曲用 Iz，w 沿局部 z 绕 y 弯曲用 Iy）：
//   eps0   = deff[6]/L
//   kz(ξ)  = [(−4+6ξ)·θz1 + (−2+6ξ)·θz2]/L,  θz1=deff[5], θz2=deff[11]
//   ky(ξ)  = −[(−4+6ξ)·θy1 + (−2+6ξ)·θy2]/L, θy1=deff[4], θy2=deff[10]
//   N      = 截面轴力； q[6]=+N, q[0]=−N
//   q[5]=−Mz(ξ=0), q[11]=+Mz(ξ=1)   （端弯矩 = ∓ 端截面弯矩）
//   q[4]=−My(ξ=0), q[10]=+My(ξ=1)
//   扭转 q[3]=GJ/L·(θx1−θx2), q[9]=−q[3]（保持线弹性，纤维本构不覆盖扭转）
//
// 竖向/横向坐标约定：sectionResponse 中 ε=ε0−κz·y+κy·z，Mz=−∫σ·y·dA，
// My=+∫σ·z·dA。上述曲率符号使弹性段 q 与 Kl12·deff 严格相等，
// 矩形纤维离散对 A/Iy/Iz 精确二阶积分（与网格数无关）。
inline Eigen::Matrix<double, 12, 1> crFiberLocalForce(
        const CRElemData::FiberNlData& fn,
        const Eigen::Matrix<double, 12, 1>& deff,
        double Lref, double GJ) {
    Eigen::Matrix<double, 12, 1> q = Eigen::Matrix<double, 12, 1>::Zero();
    const double L = std::max(Lref, 1.0e-12);
    const double eps0 = deff[6] / L;
    const double kz0 = -(4.0 * deff[5] + 2.0 * deff[11]) / L;
    const double kz1 =  (2.0 * deff[5] + 4.0 * deff[11]) / L;
    const double ky0 = -(4.0 * deff[4] + 2.0 * deff[10]) / L;
    const double ky1 =  (2.0 * deff[4] + 4.0 * deff[10]) / L;
    const SectionResponse r0 = sectionResponse(fn.sec, fn.mats, eps0, kz0, ky0);
    const SectionResponse r1 = sectionResponse(fn.sec, fn.mats, eps0, kz1, ky1);
    const double N = r0.N;
    q[0] = -N;  q[6] = N;
    q[5] = -r0.Mz;  q[11] = r1.Mz;
    q[4] = -r0.My;  q[10] = r1.My;
    // 端剪力由"无分布荷载的梁段平衡"给出，与材料本构无关：
    //   q[1]=(q[5]+q[11])/L, q[7]=-q[1]（绕 z 弯曲，y 向剪力）
    //   q[2]=-(q[4]+q[10])/L, q[8]=-q[2]（绕 y 弯曲，z 向剪力）
    // 线弹性段这与 Kl12 的 6EI/L² 耦合项严格相等（已由 FEQ 校验）。
    q[1] = (q[5] + q[11]) / L;  q[7] = -q[1];
    q[2] = -(q[4] + q[10]) / L; q[8] = -q[2];
    const double GJL = GJ / L;
    q[3] = GJL * (deff[3] - deff[9]);
    q[9] = -q[3];
    return q;
}

// 纤维梁局部一致切线 Km = ∂q/∂deff（中心差分，opt-in 路径规模足够；
// 自动覆盖 D12/D13/D23 耦合与弹塑性加载/卸载活动集，比手拼 D 矩阵稳健）。
// deff[0..2]/[7..8] 是 CR 参考系里恒零的横向平动，crFiberLocalForce 不依赖，
// 对应列自然为 0（与 Kl12 在这些行/列恒零一致）。
inline void crFiberLocalTangent(
        const CRElemData::FiberNlData& fn,
        const Eigen::Matrix<double, 12, 1>& deff,
        double Lref, double GJ,
        Eigen::Matrix<double, 12, 12>& Km) {
    Km.setZero();
    for (int j = 0; j < 12; ++j) {
        const double h = 1.0e-7 * (std::abs(deff[j]) + 1.0e-3);
        Eigen::Matrix<double, 12, 1> dp = deff, dm = deff;
        dp[j] += h; dm[j] -= h;
        Km.col(j) = (crFiberLocalForce(fn, dp, Lref, GJ)
                   - crFiberLocalForce(fn, dm, Lref, GJ)) / (2.0 * h);
    }
    Km = 0.5 * (Km + Km.transpose());
}

// 单元内力（可选：一致切线刚度、局部内力、轴力）。
// 统一用 14 维容器承载（12/6 自由度取前 n 个分量）。
inline void crElementInternal(const CRElemData& ed,
                              const Eigen::Matrix<double, 14, 1>& ue,
                              Eigen::Matrix<double, 14, 1>& fe,
                              bool wantTangent,
                              Eigen::Matrix<double, 14, 14>* Ke = nullptr,
                              Eigen::Matrix<double, 14, 1>* ql = nullptr,
                              double* axial = nullptr,
                              bool tangentByFD = false) {
    bool tangentOk = false;      // 解析切线是否可用（退化时为 false，退回差分）
    // 由单元位移向量算全局内力（含 12/14 两种梁与轴向单元）；
    // Kout 非空时同时给出**解析**一致切线
    auto eval = [&](const Eigen::Matrix<double, 14, 1>& v,
                    Eigen::Matrix<double, 14, 14>* Kout) -> Eigen::Matrix<double, 14, 1> {
        Eigen::Matrix<double, 14, 1> f = Eigen::Matrix<double, 14, 1>::Zero();

        if (ed.n == 6) {
            // ---------------- 轴向单元（TRUSS / CABLE / STRUT）----------------
            const Vec3 u1 = v.segment<3>(0), u2 = v.segment<3>(3);
            const Vec3 p1c = ed.p1 + u1, p2c = ed.p2 + u2;
            const Vec3 l = p2c - p1c;
            const double Ln = std::max(l.norm(), 1e-12);
            const Vec3 c = l / Ln;
            const double Lh = std::sqrt(l.x() * l.x() + l.y() * l.y());
            const double EA = ed.Eeff * ed.A;
            const bool tensionOnly = (ed.type == "CABLE");
            const bool sag = tensionOnly && ed.w > 0.0;
            double N = 0.0;
            if (sag) {
                // 缆索垂度：弦长 → 索力走浅垂度弹性悬链线的精确反解
                // （N = N(Ln, Lh)，下面给出它的两个偏导，二者共同构成切线）
                N = cableTensionFromChord(Ln, ed.L0, EA, ed.w, Lh);
            } else {
                N = EA / ed.L0 * (Ln - ed.L0);
            }
            N -= EA * ed.istrnEff;                   // 初应变（可作为索力调整手段）
            const bool slack = (tensionOnly && N < 0.0);
            if (slack) N = 0.0;                      // 索：松弛时不传力
            f.segment<3>(0) = -N * c;
            f.segment<3>(3) = N * c;
            if (ql) { (*ql).setZero(); (*ql)[0] = -N; (*ql)[1] = N; }
            if (axial) *axial = N;

            // ---- 解析切线 ----
            // f = [-N·c; N·c]，N = N(Ln, Lh)，Ln、Lh 都只通过 l = p2c-p1c 依赖位移：
            //     a = k1·c + k2·g,  k1 = ∂N/∂Ln, k2 = ∂N/∂Lh, g = (lx,ly,0)/Lh
            //     K = [[G, -G], [-G, G]],   G = c·aᵀ - (N/Ln)·(I - c cᵀ)
            // 松弛索不传力 ⇒ 切线为零（与差分的活动集一致）。
            if (Kout) {
                Kout->setZero();
                if (!slack) {
                    double k1 = EA / ed.L0, k2 = 0.0;
                    if (sag && Lh > 1e-12) {
                        // 隐式求导：g(T,Ln,Lh) = L0 + L0T/EA - cSag/T² - Ln = 0
                        //   ∂T/∂Ln = 1/(L0/EA + 2cSag/T³)  ← 就是 Ernst 切线 Eeq·A/L0
                        //   ∂T/∂Lh = k1·w²Lh²/(8T²)
                        const double Tstar = N + EA * ed.istrnEff;   // 未扣初应变的索力
                        const double cSag = ed.w * ed.w * Lh * Lh * Lh / 24.0;
                        if (Tstar > 1e-6) {
                            k1 = 1.0 / (ed.L0 / EA + 2.0 * cSag / (Tstar * Tstar * Tstar));
                            k2 = k1 * (ed.w * ed.w * Lh * Lh / (8.0 * Tstar * Tstar));
                        }
                    }
                    const Vec3 g = (k2 != 0.0 && Lh > 1e-12)
                                       ? Vec3(l.x() / Lh, l.y() / Lh, 0.0)
                                       : Vec3::Zero();
                    const Vec3 a = k1 * c + k2 * g;
                    const Eigen::Matrix3d Pm =
                        Eigen::Matrix3d::Identity() - c * c.transpose();
                    const Eigen::Matrix3d G = c * a.transpose() + (N / Ln) * Pm;
                    Kout->block<3, 3>(0, 0) = G;
                    Kout->block<3, 3>(0, 3) = -G;
                    Kout->block<3, 3>(3, 0) = -G;
                    Kout->block<3, 3>(3, 3) = G;
                }
                tangentOk = true;
            }
            return f;
        }

        // ---------------- 梁单元 ----------------
        const bool b7 = (ed.n == 14);
        const int off = b7 ? 7 : 6;
        const Vec3 u1 = v.segment<3>(0);
        const Vec3 th1 = v.segment<3>(3);
        const Vec3 u2 = v.segment<3>(off);
        const Vec3 th2 = v.segment<3>(off + 3);
        const Eigen::Matrix3d T1 = expMapRot(th1) * ed.E0;
        const Eigen::Matrix3d T2 = expMapRot(th2) * ed.E0;
        CRBeamState st = crBeamState(ed.p1 + u1, ed.p2 + u2, T1, T2, ed.L0, ed.Kl12);

        if (!b7) {
            Eigen::Matrix<double, 12, 12> K12;
            Eigen::Matrix<double, 12, 1> q;
            if (ed.fibnl.enabled) {
                // ---- 第二十一次力学③：opt-in 材料非线性纤维梁 ----
                // 有效变形与线弹性路径同源：deff = st.d − d0（d0[6]=istrnEff·L0）。
                // Lref 用参考弦长（与 Kl12 构造长度一致），保证弹性段逐位复现；
                // GJ 扭转不参与纤维本构，保持线弹性。
                Eigen::Matrix<double, 12, 1> deff = st.d;
                deff[6] -= ed.istrnEff * ed.L0;
                const double Lg = (ed.p2 - ed.p1).norm();
                const double GJ = ed.G * ed.J;
                q = crFiberLocalForce(ed.fibnl, deff, Lg, GJ);
                if (Kout) {
                    Eigen::Matrix<double, 12, 12> Km;
                    crFiberLocalTangent(ed.fibnl, deff, Lg, GJ, Km);
                    if (crBeamTangent12(st, T1, T2, ed.E0, th1, th2, Km, q, K12)) {
                        Kout->setZero();
                        Kout->topLeftCorner(12, 12) = K12;
                        tangentOk = true;
                    }
                }
            } else {
                Eigen::Matrix<double, 12, 1> d0 = Eigen::Matrix<double, 12, 1>::Zero();
                d0[6] = ed.istrnEff * ed.L0;
                q = st.q - ed.Kl12 * d0;
                if (Kout) {
                    if (crBeamTangent12(st, T1, T2, ed.E0, th1, th2, ed.Kl12, q, K12)) {
                        Kout->setZero();
                        Kout->topLeftCorner(12, 12) = K12;
                        tangentOk = true;
                    }
                }
            }
            // B5 共转链无应力曲率：与线性链 elementEquivalentLoad3D() 严格同式。
            // 线性：端内力 = Kl·u − f_eq，f_eq(θy1)=−EIy·κ0y、
            // f_eq(θy2)=+EIy·κ0y（θz 同式）。故在局部端力 q 上减去 f_eq：
            //   q[4]  += EIy·κ0y,  q[10] -= EIy·κ0y
            //   q[5]  += EIz·κ0z,  q[11] -= EIz·κ0z
            // 这样共转与线性都有 M=EI(κ−κ0)，零外荷载悬臂自平衡成常曲率圆弧。
            // Eeff 已含 χφ（crMakeElemData: E/(1+χφ)），故与线性链 χφ 同源。
            // q 同时喂给 crBeamTangent12 的几何项，初弯矩的随动刚度自动一致。
            if (ed.k0y != 0.0 || ed.k0z != 0.0) {
                const double m0y = ed.Eeff * ed.Iy * ed.k0y;
                const double m0z = ed.Eeff * ed.Iz * ed.k0z;
                q[4]  += m0y;  q[10] -= m0y;
                q[5]  += m0z;  q[11] -= m0z;
            }
            f.head<12>() = st.B.transpose() * q;
            if (ql) { (*ql).setZero(); ql->head<12>() = q; }
            if (axial) *axial = -q[0];          // q[0] = -N（受拉为正）
            return f;
        }

        // BEAM7：翘曲 φ 是绕局部 x 轴的标量，随体坐标下不变号
        Eigen::Matrix<double, 14, 1> d14 = Eigen::Matrix<double, 14, 1>::Zero();
        for (int i = 0; i < 6; ++i) { d14[i] = st.d[i]; d14[7 + i] = st.d[6 + i]; }
        d14[6] = v[6];
        d14[13] = v[13];
        Eigen::Matrix<double, 14, 1> d0 = Eigen::Matrix<double, 14, 1>::Zero();
        d0[7] = ed.istrnEff * ed.L0;
        const Eigen::Matrix<double, 14, 1> q = ed.Kl14 * (d14 - d0);

        Eigen::Matrix<double, 14, 14> B14 = Eigen::Matrix<double, 14, 14>::Zero();
        for (int i = 0; i < 6; ++i) {
            for (int j = 0; j < 6; ++j) {
                B14(i, j) = st.B(i, j);
                B14(i, 7 + j) = st.B(i, 6 + j);
                B14(7 + i, j) = st.B(6 + i, j);
                B14(7 + i, 7 + j) = st.B(6 + i, 6 + j);
            }
        }
        B14(6, 6) = 1.0;
        B14(13, 13) = 1.0;
        const Eigen::Matrix<double, 14, 1> f14 = B14.transpose() * q;
        f.head<14>() = f14;
        if (ql) *ql = q;
        if (axial) *axial = -q[0];
        if (Kout) {
            // 12 维的几何刚度与 ∂d/∂u（B14 对位移的依赖与 B 完全同源），
            // 材料项必须用 14 维的 Kl14（含翘曲—扭转耦合，不能靠嵌入代替）。
            Eigen::Matrix<double, 12, 1> q12;
            for (int i = 0; i < 6; ++i) { q12[i] = q[i]; q12[6 + i] = q[7 + i]; }
            Eigen::Matrix<double, 12, 12> Ktmp, Kg12, Bd12;
            if (crBeamTangent12(st, T1, T2, ed.E0, th1, th2, ed.Kl12, q12, Ktmp, &Kg12, &Bd12)) {
                const auto idx = [](int i) { return (i < 6) ? i : i + 1; };
                Eigen::Matrix<double, 14, 14> Bd14 = Eigen::Matrix<double, 14, 14>::Zero();
                for (int i = 0; i < 12; ++i)
                    for (int j = 0; j < 12; ++j) Bd14(idx(i), idx(j)) = Bd12(i, j);
                Bd14(6, 6) = 1.0;
                Bd14(13, 13) = 1.0;
                Eigen::Matrix<double, 14, 14> K14 = B14.transpose() * (ed.Kl14 * Bd14);
                for (int i = 0; i < 12; ++i)
                    for (int j = 0; j < 12; ++j) K14(idx(i), idx(j)) += Kg12(i, j);
                K14 = 0.5 * (K14 + K14.transpose());
                Kout->setZero();
                *Kout = K14;
                tangentOk = true;
            }
        }
        return f;
    };

    // ---------------- 一致切线 ----------------
    // 默认走解析式（见上文 crBeamTangent12 / 轴向单元的 G 块）：成本约等于
    // 1 次内力评估 + O(n³) 矩阵运算，而差分要 2n 次内力评估（实测 26.7 倍）。
    // tangentByFD = true 保留原差分路径，作为解析式的**黄金基线**（回归测试
    // 逐元素对照）与退化情形的兜底。
    const bool wantAnalytic = wantTangent && Ke && !tangentByFD;
    Eigen::Matrix<double, 14, 14> Kt = Eigen::Matrix<double, 14, 14>::Zero();
    fe = eval(ue, wantAnalytic ? &Kt : nullptr);

    if (wantTangent && Ke) {
        if (wantAnalytic && tangentOk) {
            *Ke = Kt;
        } else {
            // 单元级中心差分：扰动直接加在自由度上（转角按空间增量约定经
            // expMapRot 施加），因此与内力严格共轭。
            const double h = 1e-5;   // 1e-6 时转角自由度上噪声过大，1e-5 兼顾截断与舍入
            for (int j = 0; j < ed.n; ++j) {
                Eigen::Matrix<double, 14, 1> vp = ue, vm = ue;
                vp[j] += h;
                vm[j] -= h;
                const Eigen::Matrix<double, 14, 1> fp = eval(vp, nullptr);
                const Eigen::Matrix<double, 14, 1> fm = eval(vm, nullptr);
                Kt.block(0, j, ed.n, 1) = (fp - fm).head(ed.n) / (2.0 * h);
            }
            // 差分带来的轻微非对称 → 对称化（保证稀疏 LDLT 行为一致）
            Kt.topLeftCorner(ed.n, ed.n) =
                0.5 * (Kt.topLeftCorner(ed.n, ed.n) + Kt.topLeftCorner(ed.n, ed.n).transpose());
            *Ke = Kt;
        }
    }
}


}  // namespace fem
