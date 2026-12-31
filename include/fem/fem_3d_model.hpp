#pragma once

// 模型/单元刚度/索垂度/剪切/释放/蠕变/自由度映射。2026-12-28 自 fem_3d.hpp 拆出（内容逐行未改）。
// 复用 fem.hpp 中的稀疏求解器与 Dirichlet 处理（applyDirichlet / solve）。
#include "fem.hpp"
#include "code_loads.hpp"
#include "prestress_loss.hpp"
#include "section.hpp"
#include "temperature_profile.hpp"

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>


namespace fem {

using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;
using SparseMat3D = Eigen::SparseMatrix<double>;

struct Model3D;
inline std::vector<double> solveModel3D(
    const Model3D& m, SolverType type = SolverType::SimplicialLDLT);


// 三维欧拉-伯努利梁局部刚度矩阵，12 自由度：
// [u1,v1,w1,θx1,θy1,θz1,u2,v2,w2,θx2,θy2,θz2]
inline Eigen::Matrix<double, 12, 12> beam3DLocalStiffness(
    double E, double A, double Iy, double Iz, double J, double G, double L) {
    if (L <= 0.0) throw std::runtime_error("三维梁单元长度为零");
    Eigen::Matrix<double, 12, 12> K = Eigen::Matrix<double, 12, 12>::Zero();
    const double EAL = E * A / L;
    const double kz = E * Iz / (L * L * L);
    const double ky = E * Iy / (L * L * L);
    const double GJL = G * J / L;

    K(0, 0) = EAL;  K(0, 6) = -EAL;
    K(6, 0) = -EAL; K(6, 6) = EAL;

    K(1, 1) = 12 * kz; K(1, 5) = 6 * kz * L; K(1, 7) = -12 * kz; K(1, 11) = 6 * kz * L;
    K(5, 1) = 6 * kz * L; K(5, 5) = 4 * kz * L * L; K(5, 7) = -6 * kz * L; K(5, 11) = 2 * kz * L * L;
    K(7, 1) = -12 * kz; K(7, 5) = -6 * kz * L; K(7, 7) = 12 * kz; K(7, 11) = -6 * kz * L;
    K(11, 1) = 6 * kz * L; K(11, 5) = 2 * kz * L * L; K(11, 7) = -6 * kz * L; K(11, 11) = 4 * kz * L * L;

    K(2, 2) = 12 * ky; K(2, 4) = -6 * ky * L; K(2, 8) = -12 * ky; K(2, 10) = -6 * ky * L;
    K(4, 2) = -6 * ky * L; K(4, 4) = 4 * ky * L * L; K(4, 8) = 6 * ky * L; K(4, 10) = 2 * ky * L * L;
    K(8, 2) = -12 * ky; K(8, 4) = 6 * ky * L; K(8, 8) = 12 * ky; K(8, 10) = 6 * ky * L;
    K(10, 2) = -6 * ky * L; K(10, 4) = 2 * ky * L * L; K(10, 8) = 6 * ky * L; K(10, 10) = 4 * ky * L * L;

    K(3, 3) = GJL; K(3, 9) = -GJL;
    K(9, 3) = -GJL; K(9, 9) = GJL;
    return K;
}

// 第四十七次 B3：3D Timoshenko 局部刚度。Phi=0 时直接回退到上面既有
// Euler-Bernoulli 函数，保证默认路径逐位不变；Phi>0 时复用 BeamElement
// 已经与 2D EulerBeam2D(Phi) 对齐的公式，不另写一份会漂移的矩阵。
inline Eigen::Matrix<double, 12, 12> beam3DTimoshenkoLocalStiffness(
    double E, double A, double Iy, double Iz, double J, double G, double L,
    double phiY, double phiZ) {
    if (phiY == 0.0 && phiZ == 0.0)
        return beam3DLocalStiffness(E, A, Iy, Iz, J, G, L);
    BeamElement b;
    b.E = E; b.A = A; b.Iy = Iy; b.Iz = Iz; b.J = J; b.G = G;
    b.PhiY = phiY; b.PhiZ = phiZ;
    b.x0 = Vec3::Zero(); b.x1 = Vec3(L, 0.0, 0.0);
    Eigen::Matrix<double, 12, 12> K = b.localStiffness();
    return K;
}

inline Eigen::Matrix<double, 12, 12> beam3DTransformation(const Vec3& p1, const Vec3& p2) {
    Vec3 ex = p2 - p1;
    const double L = std::max(ex.norm(), 1e-12);
    ex /= L;
    Vec3 ez(0.0, 0.0, 1.0);
    if (std::abs(ex.dot(ez)) > 0.999) ez = Vec3(0.0, 1.0, 0.0);
    Vec3 ey = ez.cross(ex); ey.normalize();
    ez = ex.cross(ey); ez.normalize();
    Eigen::Matrix3d R;
    R.col(0)=ex; R.col(1)=ey; R.col(2)=ez;
    Eigen::Matrix<double, 12, 12> T = Eigen::Matrix<double, 12, 12>::Zero();
    // 方向余弦矩阵 λ = R^T 将全局位移映射到局部：u_local = λ·u_global。
    // （修正：此前误用 R，把变换矩阵转置了，导致非轴线对齐梁刚度算错。）
    for (int b=0; b<4; ++b) T.block<3,3>(3*b,3*b)=R.transpose();
    return T;
}

// 7 自由度（含翘曲）薄壁梁局部刚度，14 自由度：
// [u1,v1,w1,θx1,θy1,θz1,φ1, u2,v2,w2,θx2,θy2,θz2,φ2]
// φ = dθx/dx 为翘曲率。扭转项 = 圣维南 GJ·∫(φ)² + 翘曲 E·Iw·∫(φ')²。
inline Eigen::Matrix<double, 14, 14> beam7LocalStiffness(
    double E, double A, double Iy, double Iz, double J, double G, double Iw, double L) {
    if (L <= 0.0) throw std::runtime_error("7 自由度梁单元长度为零");
    Eigen::Matrix<double, 14, 14> K = Eigen::Matrix<double, 14, 14>::Zero();
    const double EAL = E * A / L;
    const double kz = E * Iz / (L * L * L);
    const double ky = E * Iy / (L * L * L);

    K(0, 0) = EAL;  K(0, 7) = -EAL;
    K(7, 0) = -EAL; K(7, 7) = EAL;

    // 绕 z 轴弯曲（v,θz）：1,5,8,12
    K(1, 1) = 12*kz; K(1, 5) = 6*kz*L; K(1, 8) = -12*kz; K(1, 12) = 6*kz*L;
    K(5, 1) = 6*kz*L; K(5, 5) = 4*kz*L*L; K(5, 8) = -6*kz*L; K(5, 12) = 2*kz*L*L;
    K(8, 1) = -12*kz; K(8, 5) = -6*kz*L; K(8, 8) = 12*kz; K(8, 12) = -6*kz*L;
    K(12, 1) = 6*kz*L; K(12, 5) = 2*kz*L*L; K(12, 8) = -6*kz*L; K(12, 12) = 4*kz*L*L;

    // 绕 y 轴弯曲（w,θy）：2,4,9,11（耦合符号相反）
    K(2, 2) = 12*ky; K(2, 4) = -6*ky*L; K(2, 9) = -12*ky; K(2, 11) = -6*ky*L;
    K(4, 2) = -6*ky*L; K(4, 4) = 4*ky*L*L; K(4, 9) = 6*ky*L; K(4, 11) = 2*ky*L*L;
    K(9, 2) = -12*ky; K(9, 4) = 6*ky*L; K(9, 9) = 12*ky; K(9, 11) = 6*ky*L;
    K(11, 2) = -6*ky*L; K(11, 4) = 2*ky*L*L; K(11, 9) = 6*ky*L; K(11, 11) = 4*ky*L*L;

    // 扭转（θx,φ）：3,6,10,13。翘曲项按梁弯曲刚度，圣维南项按 ∫N'^T N'。
    const double kw = E * Iw / (L * L * L);
    const double ks = G * J / L;
    K(3, 3)   += 12*kw;      K(3, 6)   += 6*kw*L;    K(3, 10)  += -12*kw;     K(3, 13)  += 6*kw*L;
    K(6, 3)   += 6*kw*L;     K(6, 6)   += 4*kw*L*L;  K(6, 10)  += -6*kw*L;    K(6, 13)  += 2*kw*L*L;
    K(10, 3)  += -12*kw;     K(10, 6)  += -6*kw*L;   K(10, 10) += 12*kw;      K(10, 13) += -6*kw*L;
    K(13, 3)  += 6*kw*L;     K(13, 6)  += 2*kw*L*L;  K(13, 10) += -6*kw*L;    K(13, 13) += 4*kw*L*L;

    K(3, 3)   += 6.0/5.0*ks;   K(3, 6)   += L/10.0*ks;      K(3, 10)  += -6.0/5.0*ks;  K(3, 13)  += L/10.0*ks;
    K(6, 3)   += L/10.0*ks;    K(6, 6)   += 2.0*L*L/15.0*ks; K(6, 10)  += -L/10.0*ks;   K(6, 13)  += -L*L/30.0*ks;
    K(10, 3)  += -6.0/5.0*ks;  K(10, 6)  += -L/10.0*ks;     K(10, 10) += 6.0/5.0*ks;   K(10, 13) += -L/10.0*ks;
    K(13, 3)  += L/10.0*ks;    K(13, 6)  += -L*L/30.0*ks;   K(13, 10) += -L/10.0*ks;   K(13, 13) += 2.0*L*L/15.0*ks;
    return K;
}

// 7 自由度梁变换（全局->局部）。每节点：平动/转动用 λ=R^T，翘曲率 φ 不参与旋转。
inline Eigen::Matrix<double, 14, 14> beam7Transformation(const Vec3& p1, const Vec3& p2) {
    Vec3 ex = p2 - p1;
    const double L = std::max(ex.norm(), 1e-12);
    ex /= L;
    Vec3 ez(0.0, 0.0, 1.0);
    if (std::abs(ex.dot(ez)) > 0.999) ez = Vec3(0.0, 1.0, 0.0);
    Vec3 ey = ez.cross(ex); ey.normalize();
    ez = ex.cross(ey); ez.normalize();
    Eigen::Matrix3d R;
    R.col(0)=ex; R.col(1)=ey; R.col(2)=ez;
    const Eigen::Matrix3d lam = R.transpose();
    Eigen::Matrix<double, 14, 14> T = Eigen::Matrix<double, 14, 14>::Zero();
    for (int n = 0; n < 2; ++n) {
        const int b = 7 * n;
        T.block<3, 3>(b, b) = lam;         // u,v,w
        T.block<3, 3>(b + 3, b + 3) = lam; // θx,θy,θz
        T(b + 6, b + 6) = 1.0;             // φ
    }
    return T;
}

inline Eigen::Matrix<double, 6, 6> truss3DStiffness(double E, double A, const Vec3& p1, const Vec3& p2) {
    const Vec3 d = p2 - p1;
    const double L = d.norm();
    if (L <= 0.0) throw std::runtime_error("三维桁架单元长度为零");
    const Vec3 c = d / L;
    const Mat3 K = (E * A / L) * (c * c.transpose());
    Eigen::Matrix<double, 6, 6> Ke = Eigen::Matrix<double, 6, 6>::Zero();
    Ke.block<3, 3>(0, 0) = K;
    Ke.block<3, 3>(0, 3) = -K;
    Ke.block<3, 3>(3, 0) = -K;
    Ke.block<3, 3>(3, 3) = K;
    return Ke;
}

// ==================== 缆索垂度：索力 ↔ 弦长 ====================
//
// 这一段放在线性内核里，而不是非线性内核里，是为了让**两条路径共用同一
// 个式子**：施工阶段调索（线性、增量法）要把"目标索力"翻译成"无应力索长"，
// 成桥态找形（几何非线性）要用同一个关系反算 L0。两边各写一份的话，迟早
// 会漂移成两个不同的物理模型——而阶段索力与成桥态索力是要互相校核的。
//
// 缆索不是直杆：自重让它垂成悬链线，弦的伸长因此"看起来"更软。浅垂度
// （f/L < 1/8，斜拉桥拉索与悬索桥主缆均满足）下的力-伸长关系：
//
//      Ln = L0·(1 + T/(EA)) - w²·Lh³/(24·T²)
//
// 其中 Ln = 弦长，L0 = 无应力（弧）长度，Lh = 弦的水平投影，w = 单位长重度。
// 第二项即垂度缩短量 s(T) = w²Lh³/(24T²)（抛物线悬链线结果）：索绷得越紧，
// 垂度越小、弦越长；索放松则垂度增大、弦缩短。
//
// 对该关系求导即得**切线刚度**（注意分母里的 L0 不能省）：
//
//      dT/dLn = 1 / (L0/(EA) + w²Lh³/(12T³))
//             = (EA/L0) / (1 + w²·Lh³·EA/(12·T³·L0)) = Eeq·A/L0
//      Eeq    = E / (1 + w²·Lh³·E·A/(12·T³·L0))   ← 这正是 Ernst 等效弹模
//
// 标准 Ernst 式写作 E/(1 + (wL)²EA/(12T³))，那里默认 L ≈ L0 ≈ Lh；
// 本内核保留分母中的 L0，使"内力—切线"严格共轭（二者只差 O(弹性应变)）。
//
// 注意：上式是**固定水平投影 Lh** 下的偏导，正是 Ernst 式的定义（Ernst 推导
// 时把水平跨径 L 当常量）。单元实际切线由差分对节点位置求得，会额外带上
// ∂/∂Lh 项（端点沿弦向移动时 Lh 同时变），量级仅 O(垂度²)；它与内力严格
// 共轭，才是 Newton 二次收敛的保证。Ernst 模量在这里的定位是"工程上可读
// 的等效弹模"，而不是切线的替代品。

// 由弦长反解索力（浅垂度弹性悬链线）。T>0 唯一解（g 单调）。
inline double cableTensionFromChord(double Ln, double L0, double EA, double w, double Lh) {
    if (w <= 0.0 || Lh <= 1e-12) {
        return EA * (Ln - L0) / L0;          // 竖直索或未给重度：退化为直杆
    }
    const double cSag = w * w * Lh * Lh * Lh / 24.0;    // s(T) = cSag / T²
    // 初值：张紧时用直杆估计；松弛时用抛物线垂度下的水平力估计
    double T = EA * (Ln - L0) / L0;
    if (T < 1e-6) {
        const double slack = std::max(L0 - Ln, 1e-9);
        T = std::max(w * Lh * Lh / (8.0 * std::sqrt(3.0 * Lh * slack / 8.0)), 1e-3);
    }
    // g(T) = L0 + L0·T/EA - cSag/T² - Ln；g'(T) = L0/EA + 2cSag/T³ > 0
    for (int it = 0; it < 60; ++it) {
        const double g = L0 + L0 * T / EA - cSag / (T * T) - Ln;
        const double gp = L0 / EA + 2.0 * cSag / (T * T * T);
        const double step = g / gp;
        T -= step;
        if (T < 1e-6) T = 1e-6;             // 防止 Newton 步长跨越奇点
        if (std::abs(step) <= 1e-12 * std::max(1.0, T)) break;
    }
    return T;
}

// ① 由设计弦长与目标索力闭式反算无应力（下料）索长。
//    即 Ln = L0(1 + T/EA) - s(T) 对 L0 求解，s(T) = w²Lh³/(24T²)。
inline double cableUnstrainedLengthForTension(double chordTarget, double T,
                                              double EA, double w, double Lh) {
    if (T <= 0.0) throw std::runtime_error("反算下料索长：目标索力必须为正");
    double sag = 0.0;
    if (w > 0.0 && Lh > 1e-12) sag = w * w * Lh * Lh * Lh / (24.0 * T * T);
    return (chordTarget + sag) / (1.0 + T / EA);
}

// 变截面梁单元：截面属性沿梁轴在控制点间线性插值，取 [s1,s2] 中点处截面
// 作为该单元的等效常截面（与 2D 变截面“单元中点截面”近似一致）。
inline BeamElement beamElementFromSection(const VariableSection& vs,
                                          double s1, double s2,
                                          const Vec3& p1, const Vec3& p2,
                                          double E, double G) {
    const SectionProperties sec = elementMidSection(vs, s1, s2);
    BeamElement b;
    b.E = E; b.G = G;
    b.A = sec.A; b.Iy = sec.Iy; b.Iz = sec.Iz; b.J = sec.J;
    b.x0 = p1; b.x1 = p2;
    return b;
}

struct Node3D {
    int id = 0;
    Vec3 x = Vec3::Zero();
};

struct Element3D {
    int id = 0;
    std::string type = "TRUSS";
    double E = 0.0, A = 0.0;
    double Iy = 0.0, Iz = 0.0, J = 0.0, G = 0.0;
    double Iw = 0.0;                 // 扇形惯性矩/翘曲常数（BEAM7 约束扭转用）
    double dens = 0.0, addmass = 0.0;   // 密度 kg/m^3、附加线质量 kg/m（模态/自重）
    // 第五十一次 opt-in：3D 温度荷载入口（对标 2D 的 alpha/h + ETMP/GTMP）。
    // alpha = 线膨胀系数 1/℃（默认 0 → 所有温度段早退，逐字节不变）；
    // h     = 截面高度 m（梯度温度 M=EIαΔT/h 用，默认 0 → 梯度请求显式拒绝）。
    // 随 *R 的 ALPHA=/H= 继承，可由 *EN 的 ALPHA=/H= 单元级覆盖。
    double alpha = 0.0;
    double h = 0.0;
    int realId = 0;            // *REAL 编号（温度梯度查找截面宽度剖面用）
    double istrn = 0.0;
    // 无应力长度（m）：CABLE/索长迭代用；<=0 表示取几何长度。
    // 索的"无应力索长"是成桥态找形的核心量——给定索力与几何即可反算 L0，
    // 给定 L0 才能在非线性求解里得到正确的成桥态（见索长迭代）。
    double L0 = 0.0;
    // 缆索单位长度重量（N/m）：>0 时启用垂度效应（浅垂度弹性悬链线 +
    // Ernst 等效模量）。斜拉桥拉索、悬索桥主缆的垂度非线性由此体现。
    double w = 0.0;
    double Wtop = 0.0, Wbot = 0.0;
    double Wy = 0.0;   // 绕 y 轴截面模量（水平弯曲 My 用）
    double Wt = 0.0;   // 扭转截面模量 J/r_max（扭转剪应力 τ=T/Wt 用）
    int n1 = 0, n2 = 0;
    // 本阶段才计入的收缩应变。增量法里全局 shrinkageEcs 不能每个阶段都加，
    // 只在单元第一次参与受力时写入这里。
    double ecs = 0.0;
    // 理论厚度 mm。0 表示没有。模型上的 creepH>0 时以模型值为准。
    double hTheory = 0.0;
    // 第二十一次力学③：材料非线性（opt-in，默认 ELASTIC → 逐位不变）。
    // matKind: ELASTIC（默认）/ STEEL（理想弹塑性，matFy>0）
    //          / CONCRETE（受拉开裂退出，matFt>0）；
    // matNfy/matNfz: 纤维网格数（沿 y/z），<=0 回退默认 8×4。
    std::string matKind = "ELASTIC";
    double matFy = 0.0, matFt = 0.0;
    int matNfy = 0, matNfz = 0;
    // 第二十六次 opt-in：成桥态无应力曲率 κ0（1/m），默认 0 = 现行为。
    // 语义是「该单元在无应力状态下固有的曲率」，属制造/设计给定参数，不由程序反算。
    // 只经 *EN 单元行的 K0Y=/K0Z= 录入；κ0=0 时以下游全部早退，逐位不变。
    double k0y = 0.0, k0z = 0.0;
    // 第四十八次 B2c opt-in：κ0 的施加龄期 tκ（天），0 = 跟随模型 K0T/creepT0。
    // 默认 0 且模型未开 K0COUPLE 时不参与计算，逐位不变。
    double k0Age = 0.0;
    // 第四十七次 B3 opt-in：3D Timoshenko 剪切变形梁。默认全 0 = 现有
    // Euler-Bernoulli 链逐位不变。ASY/ASZ 是抵抗 Vy/Vz 的有效剪切面积 m²；
    // KY/KZ 是剪切修正系数（值 × A 得到有效剪切面积），K 是二者同值简写。
    // 只有模型级 SHEAR3D=1 时这些字段才参与计算；缺项/负值显式拒绝。
    double asY = 0.0, asZ = 0.0;
    double kY = 0.0, kZ = 0.0;

    // 第四十九次 S1 opt-in：离散弹簧/质量/阻尼单元（对标 COMBIN14/MASS21）。
    // 与既有「接地弹簧」（*BOUNDARY K=）是两套入口：这里是 *ET + *EN 真单元。
    // 默认全 0；模型里没有这三种类型时所有既有链逐位不变。
    int edof = 0;              // 作用的自由度 1~6；0=默认（见下方注释）
    double springK = 0.0;      // SPRING 刚度 N/m（转动自由度 N·m/rad）
    double pointMass = 0.0;    // MASS 点质量 kg（edof=0 时作用于 1~3 平动）
    double dampC = 0.0;        // DAMP 阻尼 N·s/m（转动自由度 N·m·s/rad）
    // 第五十次 S2 opt-in：INERTER 惯容单元（inerter，两节点相对加速度元件）。
    // 本构 F = b·(a1−a2)，b 为惯容 kg；装进一致质量矩阵 b·[[1,−1],[−1,1]]。
    // 与 MASS 的差别：不依赖惯性参考系、自重为零、可作为悬浮质量使用。
    double inerterB = 0.0;     // INERTER 惯容 kg（转动自由度 kg·m²）
    // 3D BEAM 端部释放的局部自由度编号（0..11，空=无释放）：
    // 局部排列 [u1,v1,w1,θx1,θy1,θz1,u2,v2,w2,θx2,θy2,θz2]；
    // 释放后的 12×12 刚度/等效荷载由静力凝聚得到，仅线性静力与阶段求解支持。
    std::vector<int> releases;
};

// 离散单元判定：这些单元没有 E/A/I，不能走梁/桁架装配链。
inline bool isDiscrete3D(const Element3D& e) {
    return e.type == "SPRING" || e.type == "MASS" || e.type == "DAMP"
        || e.type == "INERTER";
}

// 三维约束：节点 + 自由度(1~6) + 指定位移值。
// value 默认 0；非零即支座沉降 / 强制位移。
// （旧实现只有 (node, dof) 两个字段，且求解时硬编码 F(d)=0，
//  三维模型完全无法计算支座沉降工况。）
struct Constraint3D {
    int node = 0;
    int dof = 1;
    double value = 0.0;
    double k = 0.0;   // 弹性支承刚度（>0 为弹簧，0 为刚性约束）
};

struct Model3D {
    std::map<int, Vec3> nodes;
    std::vector<Element3D> elements;
    std::vector<Constraint3D> constraints;
    std::vector<std::tuple<int, int, double>> loads; // node, dof, value

    // ---- 约束方程 CE（索鞍顶推等相对位移工况；opt-in，默认空 → 逐位不变）----
    // 语义与 2D 完全一致：sum(coef_i * u(node_i, dof_i)) = constant。
    // 3D 自由度 dof ∈ 1~6（UX/UY/UZ/ROTX/ROTY/ROTZ）；只有该节点确实拥有该
    // 自由度时（见 DofMap3D.safeDof）才装配，纯轴向节点的转动项会被拒绝。
    struct ConstraintEquationTerm {
        int node = 0;
        int dof = 0;
        double coef = 0.0;
    };
    struct ConstraintEquation {
        int id = 0;
        double constant = 0.0;
        std::vector<ConstraintEquationTerm> terms;
    };
    std::vector<ConstraintEquation> ces;
    double cePenalty = 1e12;   // CE 罚系数；<=0 时按 max(kdiag)*1e8 自适应

    // ---- G22 opt-in：线性三维 CABLE 只受拉（受压退出）活动集迭代 ----
    // 默认 false，全部既有 .dat / 结果逐位不变。打开后仅用于**无阶段静力**线性
    // 求解：每次解出位移后检查激活 CABLE 轴力（拉为正），受压者退出刚度并重解，
    // 直到无受压索或达到上限。该路径不做几何非线性、垂度或 Ernst 等效模量；
    // 含 W= 垂度 / L0= 无应力索长 / *STAGE 的模型显式拒绝并路由到 cable_stayed。
    bool cableTensionOnly = false;
    int cableTensionOnlyMaxIter = 30;
    double cableTensionOnlyTol = 0.0;   // 压力判据容差 N；默认 0（严格 N<0）
    std::set<int> inactiveCables;       // 迭代中被置空的索单元号

    // ---- 地震等效静力荷载 opt-in：模态段追加 Mφ 惯性力向量 ----
    // 默认 false，既有 .dat / 模态段 / 结果逐位不变。打开后 formatModalSection3D
    // 在 S 行后追加 Q 行输出每阶每节点 Mφ 的 6 个自由度分量，供 BridgeStudio
    // 按 p = ω²·q·Mφ 构造与 K/M 完全同源的等效静力地震荷载并并入设计组合。
    bool seismicEquiv = false;

    // ---- 3D 单元分布荷载 / 自重（与 fem_2d.hpp 的同类字段同构）----
    // 默认全空 / 全零：不含这些关键字的旧 .dat 结果与改造前逐位一致。
    // 特别注意 g 默认是 0，而 2D 的 gy 默认 -9.81；3D 必须显式写 *GRAVITY
    // 才启用自重，否则含 DENS 的模态/成桥态算例会凭空多出静力自重。
    struct ElemLoad3D {
        int e1 = 0, e2 = 0;          // 单元号（区间已在解析时展开成单号）
        std::string dir;              // GX/GY/GZ/LX/LY/LZ
        double q1 = 0.0, q2 = 0.0;  // N/m，i/j 端强度
    };
    std::vector<ElemLoad3D> elemLoads;

    // ---- 3D 温度荷载（opt-in；默认 uniformTemp=0 且 elemTemps 空 → 逐位不变）----
    // 与 fem_2d.cpp 的 m.uniformTemp / m.elemTemps 同构，公式也一致：
    //   均匀 UNIFORM：轴力 N = E·A·α·ΔT（沿单元轴，拉为正）
    //   梯度 GRADIENT：固端弯矩 M = E·I·α·ΔT/h（梁单元，I 取弯曲轴惯性矩）
    // kind 为 "UNIFORM" / "GRADIENT"；ΔT 单位 ℃，正值升温。
    struct ElemTemp3D {
        int elem = 0;
        std::string kind = "UNIFORM";
        double dT = 0.0;
    };
    double uniformTemp = 0.0;              // *TEMPERATURE <dT>：全场均匀温升
    std::vector<ElemTemp3D> elemTemps;    // *ELEMENT_TEMPERATURE <es> <kind> <dT>

    // 规范竖向温度梯度（*TEMP_PROFILE / *STAGE_TEMP_PROFILE，opt-in）。
    // 字段与 2D Model2D::TempProfileSpec 完全同口径：T1/T2 为 ℃，A/B/H 为 m，
    // z 自截面顶面向下；B<=0 时取 H。
    struct TempProfile3D {
        bool all = false;
        std::vector<int> elems;
        double T1 = 0.0;
        double T2 = 0.0;
        double A = 0.10;
        double B = 0.0;
        double H = 0.0;
    };
    std::vector<TempProfile3D> tempProfiles;
    // 可选截面宽度剖面（*TEMP_SECTION，按 *REAL 编号索引）；未给时退回 A_sec/H 等效矩形。
    std::map<int, std::vector<TempSectionPoint>> tempSectionWidths;

    struct SelfWeight3D {
        bool all = false;
        int elem = 0;
        std::string rule;             // RHO(密度 kg/m^3) | MASS(线质量 kg/m)
        double value = 0.0;
    };
    std::vector<SelfWeight3D> selfWeights;

    // 阶段重力/自重按单元展开的内部线荷载（opt-in）：dir 为单位方向，q 为
    // 沿该方向的线荷载强度 N/m。顶层 *GRAVITY/*SELF_WEIGHT 仍走 m.g/m.selfWeights；
    // 该列表只由阶段重力/自重状态生成，默认空时既有路径逐位不变。
    struct GravityLoad3D {
        int elem = 0;
        Vec3 dir = Vec3(0.0, 0.0, 0.0);
        double q = 0.0;
    };
    std::vector<GravityLoad3D> gravityLoads;

    Vec3 g = Vec3(0.0, 0.0, 0.0);    // 重力加速度向量 m/s^2（默认 0 = 关闭）

    // 第四十七次 B3 opt-in：3D Timoshenko 剪切变形梁总开关。
    // 默认 false：所有梁仍走 Euler-Bernoulli，冻结结果逐位不变。
    // 开启后每个 BEAM 必须给出 ASY/ASZ 或 KY/KZ，否则显式拒绝（不静默兜底）。
    bool shear3d = false;

    // ---- 一条预应力筋（等效荷载法，直线 + 二次抛物线曲线）----
    //
    // 与 2D 的 `*PRESTRESS` 不同：这里**不生成力筋单元**，只把它翻译成等效
    // 节点荷载（见 solveModel3DStages 里的 applyPrestress）：
    //   1. 轴向压力 Pe，沿梁轴（两端一对，压短梁）；
    //   2. 锚固端偏心弯矩 Pe·e，绕横轴（竖向偏心 e 产生的附加弯矩）；
    //   3. 曲线筋（s≠0）的跨内反向均布力：两端锚固切线竖向力 4Pe·s/L（两端
    //      同向，指"束凹侧"）＋ 竖向均布 q = −8Pe·s/L² 节点化（首尾各半跨、
    //      中间节点全跨）。这两项合起来静力自平衡（竖向合力=0），是曲线筋
    //      "上拱"的唯一来源。s=0 时这两项均为 0，退化为直线筋。
    //
    // 约定：
    //   P   = 张拉控制力（N，正）；
    //   e   = 端部偏心（m，**形心上方为正**，即 +z 方向）；直线筋时即常偏心；
    //   s   = 矢高 = 跨中偏心 − 端部偏心（m，向上为正）。s<0 → 跨中筋更低 →
    //         产生向上的均布力 → **上拱**；s=0 → 直线筋。曲线筋的抛物线定义
    //         在首尾锚固端连线上（矢高在弦中点），故要求链共线；
    //   loss = 有效/张拉比（0<loss≤1）。两种给了法互斥：
    //          LOSS=<比值> 是「总损失打包成一个数」的简化写法；
    //          LOSSREF=<编号> 引用 *PRESTRESS_LOSS 表，按 JTG 3362-2018 §6.2
    //          分项算 σl1~σl6 后由 σpe/σcon 得到有效比。解析完成后统一写回
    //          loss，所以下面的等效荷载与结果段都只认 loss 这一个量。
    // 直线筋（s=0）**不产生上拱**——它只给轴压 + 端弯矩，跨内无反弯力。
    struct Prestress3D {
        int id = 0;
        std::vector<int> elems;      // 连续梁单元（按节点顺序，首尾即锚固端）
        double P = 0.0;
        double e = 0.0;
        double s = 0.0;              // 矢高（m，向上为正；0 = 直线筋）
        // 逐节点竖向偏心（m，向上为正，按 ELEM 链方向；空=用 e/s）。
        // 多单元链：从首列出单元不与第二单元共用的自由端出发，沿 ELEM 列表
        // 顺序逐节点；单单元：第 0 个值对应 EN 的 n1、最后对应 n2。
        std::vector<double> profile;
        double loss = 1.0;
        bool lossGiven = false;      // 是否显式写过 LOSS=（用于与 LOSSREF 互斥）
        int lossRef = 0;             // >0：引用 m.prestressLosses[lossRef]
        PrestressLossResult lossDetail;   // 分项明细（LOSSREF 路径才有）
        bool hasLossDetail = false;
        // STAGEEVOL=1（opt-in）：resolvePrestressLosses3D 只校验配置并标记；
        // 真正的有效比在阶段求解时按本束张拉龄期 t0 与当前阶段 TIME=t 算。
        bool stageEvolveConfigured = false;
        // B-6b opt-in（*STAGE_PRESTRESS 关键字模式 AP= / EP=）：
        // 钢束截面积 Ap（m²）与弹性模量 Ep（Pa），两者同时 >0 时参与
        // *STAGE COUPLE=1 的组合截面协同刚度 ΣEp·Ap 与 ΣEp·Ap·⟨e_z²⟩。
        // 默认 0 → 等效荷载口径，既有算例逐位不变。
        double Ap = 0.0, Ep = 0.0;
        // B-6c opt-in（*STAGE COUPLE=1 水平向偏心与扭转协同）：
        // 沿梁局部 y 轴的水平偏心 ey（m），eyProfile 为逐节点水平偏心
        // （点数同 elems+1，语义同 profile）。只能由关键字模式
        // EY= / EYPROFILE= 显式给出，且必须配合 COUPLE=1；默认
        // ey=0、eyProfile 空、eyGiven=false → 既有算例与 B-6b 输出逐位不变。
        double ey = 0.0;
        std::vector<double> eyProfile;
        bool eyGiven = false;
    };

    struct Stage3D {
        int id = 0;
        std::vector<int> activate;
        std::vector<int> deactivate;
        std::vector<std::tuple<int, int, double>> loads;
        // 阶段内卸除此前累计的 *STAGE_LOAD（*STAGE_UNLOAD，opt-in）。
        // 每对 (node,dof) 移除该自由度上此前各阶段累计的全部节点荷载；
        // 本阶段随后施加的 loads 仍按新荷载加入（先卸后加）。
        std::vector<std::pair<int, int>> unloadNodeDofs;
        // 阶段内单元分布荷载（*STAGE_ELEMENT_LOAD，opt-in）：e1=e2=单元号。
        // 与 2D *STAGE_ELEMENT_LOAD 同口径，仅在当前阶段增量施加；
        // 线性阶段由静态装配按一致节点荷载处理（含 BEAM 端部释放凝聚）。
        std::vector<ElemLoad3D> elemLoads;
        // 阶段内按单元卸除此前累计的 *STAGE_ELEMENT_LOAD（*STAGE_UNLOAD ELEM=）。
        std::vector<int> unloadElems;
        // 阶段重力/自重（*STAGE_GRAVITY / *STAGE_SELF_WEIGHT，opt-in，3D 线性阶段）。
        // hasGravity=true 时 gravity 自本阶段起生效并延续到后续阶段；自动密度
        // 自重对每个单元只在首次处于有重力阶段时计一次。selfWeights 为本阶段
        // 增量显式自重规则（与自动自重叠加，作用于本阶段已激活单元）。
        bool hasGravity = false;
        Vec3 gravity = Vec3(0.0, 0.0, 0.0);
        std::vector<SelfWeight3D> selfWeights;
        // 阶段温度增量（*STAGE_TEMPERATURE / *STAGE_ELEMENT_TEMPERATURE，opt-in，
        // 3D 线性阶段）：与 *STAGE_TEMP_PROFILE 同口径，本阶段增量施加到当前
        // 已激活单元，不跨阶段继承；顶层 *TEMPERATURE/*ELEMENT_TEMPERATURE 与
        // 阶段模型仍互斥。
        bool hasUniformTemp = false;
        double uniformTemp = 0.0;
        std::vector<ElemTemp3D> elemTemps;
        // ---- 本阶段的索张拉（施工阶段"调索"的唯一入口）----
        //
        // tensions:   单元号 → 目标索力 N（正为张拉）。求解时迭代无应力索长
        //             L0，使本阶段末索力命中目标。
        // unstrained: 单元号 → 无应力索长 m。直接给定下料长度，不做迭代——
        //             L0 本身就是最终答案，再迭代只会把它改掉。
        // 两者对同一单元**互斥**：同时给出直接报错，因为"迭代命中目标"与
        // "索长已给定、力是结果"是相反的语义，不能取其一了事。
        std::vector<std::pair<int, double>> tensions;
        std::vector<std::pair<int, double>> unstrained;
        // 本阶段张拉的预应力束。预应力的效应是**状态量**（张拉一次、永久存在），
        // 但阶段是增量法：等效荷载只在本阶段施加一次，产生的变形与内力通过
        // 累计位移跨阶段延续——这与索力"状态量、不累加"是同一套逻辑。
        std::vector<Prestress3D> prestresses;
        // 阶段预应力生命周期：(张拉阶段, 束号)。放张施加 -Pe、重新激活施加 +Pe；
        // 仅支持固定有效系数的等效预张拉（不能与 STAGEEVOL 混用）。
        std::vector<std::pair<int, int>> prestressRelease;
        std::vector<std::pair<int, int>> prestressReactivate;
        // 相对上一阶段已积累内力的徐变增量 Δφ。只作用在已有应力上，
        // 本阶段新荷载仍用弹性模量。静定结构的附加位移约为 Δφ 倍既有位移。
        double creepDphi = 0.0;
        // 阶段末龄期（天）。>0 且模型给了 PHI0 时，Δφ 改由 φ(t)−φ(t_prev) 计算，
        // 不再使用 creepDphi。本阶段新加的荷载要到下一龄期才开始徐变。
        double time = 0.0;
        // ---- 分级顶推 CE constant 覆盖（opt-in，默认空）----
        // CE id → 本阶段顶推量。线性 stage 解增量，写的是本阶段新增量 δ_i；
        // 非线性 stage 解全量，内核内部把历阶段 δ 累加为累计 Δ_i 后覆盖 constant。
        // 空 = 不覆盖：stage 沿用 *CE 原 constant，既有算例逐位不变。
        std::vector<std::pair<int, double>> ceConstants;
        // 本阶段施加的规范竖向温度梯度（*STAGE_TEMP_PROFILE，opt-in）。
        std::vector<TempProfile3D> tempProfiles;
        // 阶段内支座增减（*STAGE_BOUNDARY / *STAGE_UNBOUNDARY，opt-in）。
        // 与 2D 同口径：每个阶段都从基础 constraints 重新开始，本阶段先移除
        // removedConstraints，再追加 addedConstraints；added 仅本阶段有效。
        std::vector<Constraint3D> addedConstraints;
        std::vector<std::pair<int, int>> removedConstraints;
        // B-6 内核主线 opt-in：*STAGE SECONDARY=1，在本阶段用「仅预应力」
        // 工况真跑分离 JTG 3362 §6.1.6 主/次弯矩 M_p2 = M_r − M_1。
        // 默认 false：不追加求解、不输出新段，既有算例逐位不变。
        bool secondary = false;
        // B-6b 内核主线 opt-in：*STAGE COUPLE=1，把本阶段活跃的 AP/EP 束
        // 按平行轴定理并入混凝土阶段组合截面刚度 EA / EIy（见 fem_3d_stages.hpp）。
        // 默认 false：不修改装配刚度、不输出新段，既有算例逐位不变。
        bool couple = false;
        // B-6d 内核主线 opt-in：*STAGE BOND=1，在 COUPLE=1 的基础上耦合
        // section.hpp 混凝土纤维受拉开裂本构与双线性粘结滑移退化，按固定点
        // 迭代求钢束有效传递效率 η ∈ [0,1]（见 psc_bond_slip_3d.hpp）。
        // bondL 特征传递长度 m；bondS0 / bondSu 峰值与完全退粘滑移 m。
        // 默认 false / 0：不追加预解与迭代、不输出新段，既有算例逐位不变。
        bool bond = false;
        double bondL = 0.0, bondS0 = 0.0, bondSu = 0.0;
        // B-6e 内核主线 opt-in：*STAGE CRACKHIST=1，在 BOND=1 的基础上启用
        // **累计裂缝历史**——受拉开裂不可逆（施工阶段时间尺度上不愈合），
        // 本阶段有效开裂比取 ρ_hist = max(此前各阶段累计 ρ_hist, 本阶段即时
        // ρ)，并按 ρ_hist 计算滑移与 η；阶段收敛后把 ρ_hist 更新为包络。
        // 默认 false：ρ_hist 恒等于本阶段即时 ρ，链路与 B-6d 完全一致，
        // 既有算例逐位不变。循环荷载退化（疲劳 S-N）无输入数据源，仍不在列。
        bool crackHist = false;
    };
    std::vector<Stage3D> stages;
    // *PRESTRESS_LOSS 表：编号 → JTG 3362-2018 §6.2 分项损失参数。
    // 与 2D 共用 prestress_loss.hpp 的结构与公式；*STAGE 的 PRESTRESS= 用
    // LOSSREF=<编号> 引用，同一张表可被多束复用。
    std::map<int, PrestressLossInput> prestressLosses;
    double creepPhi = 0.0;
    double creepChi = 0.8;
    // 第四十八次 B2c opt-in：κ0 与龄期徐变耦合。默认 false：阶段仍用 m.creepPhi
    // 常量、dphi 仍按老口径，既有冻结结果逐位不变。
    bool k0CreepCouple = false;
    double k0CreepT = 0.0;      // κ0 加载龄期 tκ（天），0 = creepT0
    double stageTime = 0.0;     // 当前阶段末龄期（仅阶段模型内传递）
    double creepPrevTime = 0.0; // 上一阶段龄期（仅阶段模型内传递）
    // 徐变曲线 φ = φ0·[(t−t0)/(βH+t−t0)]^power。φ0=0 表示不按龄期。
    double creepPhi0 = 0.0;
    double creepT0 = 7.0;
    double creepBetaH = 700.0;
    double creepPower = 0.3;
    // 三者都大于 0 时，名义徐变系数和 βH 改按 JTG 3362 附录 C.2.1，不再用上面的 PHI0。
    // RH 为百分数，H 为理论厚度 mm，FCM 为圆柱体平均强度 MPa。
    double creepRh = 0.0;
    double creepH = 0.0;
    double creepFcm = 0.0;
    // 干燥开始龄期（天）。0 表示与加载龄期 creepT0 相同。
    // 只影响规范收缩：参与受力之前已经发生的收缩不进入平衡。
    double shrinkageTs = 0.0;
    double shrinkageEcs = 0.0;

    // 与二维 creepCoefficientAt 的简化曲线相同。t≤t0 时为 0。
    // 多龄期用相邻阶段的差值，不把整段 φ 一次乘到全部应力上。

    struct Influence3D {
        int node = 0;
        int dof = 1;
    };
    std::vector<Influence3D> influences;

    struct ElementInfluence3D {
        int elem = 0;
    };
    std::vector<ElementInfluence3D> elementInfluences;

    struct Lane3D {
        std::vector<int> nodes;
        double q = 0.0;
        double p = 0.0;
        int dof = 2;
        double reduction = 1.0;
        double impact = 1.0;
        bool autoCode = false;   // CODE=JTG_D60：按跨径自动生成车道荷载
        // 横向布载（横向分布系数法，JTG D60 多车道）：单梁模型下横向影响面
        // 退化为「横向分布系数」，即车道数 × 多车道横向折减 × 偏载增大。
        // 默认值 (1, 1.0) 等价于旧的单车道近似，向后兼容。
        int laneCount = 1;         // 横向设计车道数
        double eccentricity = 1.0; // 偏载增大系数（横向偏载对纵向内力的放大）
    };
    std::vector<Lane3D> lanes;

    struct LaneSurface3D {
        std::vector<int> xNodes;
        std::vector<int> yNodes;
        double q = 0.0;
        double p = 0.0;
        int dof = 2;
        double reduction = 1.0;
        int laneCount = 1;
        double impact = 1.0;
        bool autoCode = false;
    };
    LaneSurface3D laneSurface;
};

// ---- 第四十七次 B3：3D Timoshenko 剪切参数（opt-in，默认全关）----
struct Beam3DShearParams {
    double asY = 0.0, asZ = 0.0;   // 有效剪切面积 m²（Vy / Vz）
    double phiY = 0.0, phiZ = 0.0; // Φ=12EI/(G·As·L²)，绕 y / z 弯曲
};

// 把 ASY/ASZ 与 KY/KZ（或两者同值简写 K）解析成唯一一份有效剪切面积。
// 同一方向同时给 AS 与 K 视为歧义，显式拒绝；SHEAR3D=1 却缺项也拒绝。
inline Beam3DShearParams beam3DShearParams(const Model3D& m, const Element3D& e,
                                           double Eeff, double L) {
    Beam3DShearParams p;
    if (!m.shear3d) return p;                 // 默认早退，零污染
    if (e.type != "BEAM")
        throw std::runtime_error("SHEAR3D 只支持 BEAM 单元，收到 " + e.type
            + "（单元 " + std::to_string(e.id) + "）");
    if (!(L > 0.0) || !std::isfinite(L))
        throw std::runtime_error("SHEAR3D 单元 " + std::to_string(e.id) + " 长度非法");
    if (!(Eeff > 0.0) || !std::isfinite(Eeff) || !(e.G > 0.0) || !std::isfinite(e.G))
        throw std::runtime_error("SHEAR3D 单元 " + std::to_string(e.id)
            + " 需要正的有限 E 与 G");

    auto resolve = [&](double as, double k, const char* dir) -> double {
        const bool hasAs = as != 0.0, hasK = k != 0.0;
        if (hasAs && hasK)
            throw std::runtime_error(std::string("SHEAR3D 单元 ")
                + std::to_string(e.id) + " 的 " + dir
                + " 方向同时给了 AS 与 K，口径歧义");
        double out = hasAs ? as : (hasK ? k * e.A : 0.0);
        if (!std::isfinite(out))
            throw std::runtime_error(std::string("SHEAR3D 单元 ")
                + std::to_string(e.id) + " 的 " + dir + " 剪切面积非有限数");
        if (out <= 0.0)
            throw std::runtime_error(std::string("SHEAR3D 单元 ")
                + std::to_string(e.id) + " 缺少 " + dir
                + " 有效剪切面积（给 ASY/ASZ 或 KY/KZ）");
        return out;
    };
    p.asY = resolve(e.asY, e.kY, "Y");
    p.asZ = resolve(e.asZ, e.kZ, "Z");
    // 绕 y 弯曲用 w-θy（剪切沿 z，故 AsZ）；绕 z 弯曲用 v-θz（剪切沿 y，故 AsY）。
    p.phiY = 12.0 * Eeff * e.Iy / (e.G * p.asZ * L * L);
    p.phiZ = 12.0 * Eeff * e.Iz / (e.G * p.asY * L * L);
    return p;
}

// 模型级一致性检查：SHEAR3D=1 时至少要有一根带剪切数据的 BEAM；
// 非 BEAM 单元可以共存（索/桁架），但不得挂 ASY/ASZ/KY/KZ，否则口径歧义。
inline void validateShear3DModel(const Model3D& m) {
    if (!m.shear3d) return;
    bool anyBeam = false;
    for (const auto& e : m.elements) {
        const bool hasShearField = e.asY != 0.0 || e.asZ != 0.0 ||
                                   e.kY != 0.0 || e.kZ != 0.0;
        if (e.type != "BEAM") {
            if (hasShearField)
                throw std::runtime_error("SHEAR3D 只支持 BEAM 单元，单元 "
                    + std::to_string(e.id) + " 的类型是 " + e.type);
            continue;
        }
        anyBeam = true;
        if (!m.nodes.count(e.n1) || !m.nodes.count(e.n2)) continue;
        const double L = (m.nodes.at(e.n2) - m.nodes.at(e.n1)).norm();
        const double Eeff = e.E / (1.0 + m.creepChi * m.creepPhi);
        (void)beam3DShearParams(m, e, Eeff, L);
    }
    if (!anyBeam)
        throw std::runtime_error("SHEAR3D=1 但模型中没有 BEAM 单元");
}

// 与 beam3DLocalEndForces / assembleModel3D / crMakeElemData 共用的唯一入口。
inline Eigen::Matrix<double, 12, 12> beam3DStiffnessForElement(
    const Model3D& m, const Element3D& e, double Eeff, double L) {
    if (!m.shear3d)
        return beam3DLocalStiffness(Eeff, e.A, e.Iy, e.Iz, e.J, e.G, L);
    const auto sp = beam3DShearParams(m, e, Eeff, L);
    return beam3DTimoshenkoLocalStiffness(Eeff, e.A, e.Iy, e.Iz, e.J, e.G, L,
                                          sp.phiY, sp.phiZ);
}

// 3D 梁端释放（opt-in）：对 12×12 局部刚度与局部等效荷载做静力凝聚。
// releasedLocal 为局部自由度编号 0..11；凝聚后 Kc/Fc 的释放自由度行/列为 0，
// 保留 KrrInv / Krf 供杆端内力恢复（释放端内力强制为 0）。
struct BeamRelease3D {
    std::vector<int> freeLocal;
    std::vector<int> relLocal;
    Eigen::MatrixXd KrrInv;
    Eigen::MatrixXd Krf;
    Eigen::Matrix<double, 12, 12> Kc = Eigen::Matrix<double, 12, 12>::Zero();
    Eigen::Matrix<double, 12, 1> Fc = Eigen::Matrix<double, 12, 1>::Zero();
};

inline BeamRelease3D condenseBeamRelease3D(
        const Eigen::Matrix<double, 12, 12>& Kl,
        const Eigen::Matrix<double, 12, 1>& Fq,
        const std::vector<int>& releasedLocal) {
    BeamRelease3D out;
    std::vector<char> isRel(12, 0);
    for (int r : releasedLocal) {
        if (r < 0 || r >= 12)
            throw std::runtime_error("三维 *RELEASE 的局部自由度越界: " + std::to_string(r));
        if (isRel[static_cast<std::size_t>(r)])
            throw std::runtime_error("三维 *RELEASE 的局部自由度重复: " + std::to_string(r));
        isRel[static_cast<std::size_t>(r)] = 1;
        out.relLocal.push_back(r);
    }
    for (int i = 0; i < 12; ++i)
        if (!isRel[static_cast<std::size_t>(i)]) out.freeLocal.push_back(i);
    if (out.relLocal.empty()) {
        out.Kc = Kl;
        out.Fc = Fq;
        return out;
    }
    const int nf = static_cast<int>(out.freeLocal.size());
    const int nr = static_cast<int>(out.relLocal.size());
    Eigen::MatrixXd Kff(nf, nf), Kfr(nf, nr), Krf(nr, nf), Krr(nr, nr);
    Eigen::VectorXd Ff(nf), Fr(nr);
    for (int a = 0; a < nf; ++a) {
        const int ia = out.freeLocal[static_cast<std::size_t>(a)];
        Ff(a) = Fq(ia);
        for (int b = 0; b < nf; ++b)
            Kff(a, b) = Kl(ia, out.freeLocal[static_cast<std::size_t>(b)]);
        for (int b = 0; b < nr; ++b)
            Kfr(a, b) = Kl(ia, out.relLocal[static_cast<std::size_t>(b)]);
    }
    for (int a = 0; a < nr; ++a) {
        const int ia = out.relLocal[static_cast<std::size_t>(a)];
        Fr(a) = Fq(ia);
        for (int b = 0; b < nf; ++b)
            Krf(a, b) = Kl(ia, out.freeLocal[static_cast<std::size_t>(b)]);
        for (int b = 0; b < nr; ++b)
            Krr(a, b) = Kl(ia, out.relLocal[static_cast<std::size_t>(b)]);
    }
    Eigen::FullPivLU<Eigen::MatrixXd> lu(Krr);
    if (!lu.isInvertible())
        throw std::runtime_error(
            "三维梁端释放组合使局部刚度奇异（可能形成刚体机构）");
    out.KrrInv = lu.inverse();
    out.Krf = Krf;
    out.Kc.setZero();
    out.Fc.setZero();
    const Eigen::MatrixXd Kcff = Kff - Kfr * out.KrrInv * Krf;
    const Eigen::VectorXd Fcf = Ff - Kfr * (out.KrrInv * Fr);
    for (int a = 0; a < nf; ++a) {
        const int ia = out.freeLocal[static_cast<std::size_t>(a)];
        out.Fc(ia) = Fcf(a);
        for (int b = 0; b < nf; ++b)
            out.Kc(ia, out.freeLocal[static_cast<std::size_t>(b)]) = Kcff(a, b);
    }
    return out;
}

// 释放凝聚变换 C（12×12）：自由局部自由度取单位列，释放自由度按
// u_r = −Krr⁻¹·Krf·u_f 静态跟随，对应释放方向列保持 0。
// 对任意 12×12 局部矩阵 F（刚度、一致质量、几何刚度），
// Cᵀ·F·C 给出释放后的凝聚矩阵：自由块保留、释放行列严格为 0。
inline Eigen::Matrix<double, 12, 12> beamReleaseTransform3D(
        const BeamRelease3D& rel) {
    Eigen::Matrix<double, 12, 12> C = Eigen::Matrix<double, 12, 12>::Zero();
    const int nf = static_cast<int>(rel.freeLocal.size());
    const int nr = static_cast<int>(rel.relLocal.size());
    for (int a = 0; a < nf; ++a) {
        const int i = rel.freeLocal[static_cast<std::size_t>(a)];
        C(i, i) = 1.0;
    }
    if (nr == 0 || nf == 0) return C;
    const Eigen::MatrixXd K = rel.KrrInv * rel.Krf;   // nr × nf
    for (int a = 0; a < nr; ++a) {
        const int ia = rel.relLocal[static_cast<std::size_t>(a)];
        for (int b = 0; b < nf; ++b) {
            const int ib = rel.freeLocal[static_cast<std::size_t>(b)];
            C(ia, ib) = -K(a, b);
        }
    }
    return C;
}

// 三维梁端释放的模型级校验：仅支持 BEAM，局部自由度 0..11 且不得重复。
// 除 .dat 解析外，程序化构造 Model3D 的线性静力/阶段入口也走这里，
// 避免 BEAM7/TRUSS 带 releases 时被静默忽略。
inline void validateBeamReleases3D(const Model3D& m) {
    for (const auto& e : m.elements) {
        if (e.releases.empty()) continue;
        if (e.type != "BEAM")
            throw std::runtime_error(
                "三维 *RELEASE 仅支持 BEAM 单元（BEAM7 暂不支持）；单元 "
                + std::to_string(e.id) + " 是 " + e.type);
        std::vector<char> seen(12, 0);
        for (int r : e.releases) {
            if (r < 0 || r >= 12)
                throw std::runtime_error(
                    "三维 *RELEASE 的局部自由度越界: " + std::to_string(r));
            if (seen[static_cast<std::size_t>(r)])
                throw std::runtime_error(
                    "三维 *RELEASE 的局部自由度重复: " + std::to_string(r));
            seen[static_cast<std::size_t>(r)] = 1;
        }
    }
}

// 与线性 Timoshenko 配套的线性一致质量（平动 ρA、转动 ρI）。
// 不使用 EB Hermitian 的位移-转角耦合项，避免把三次位移形函数混进
// θ 独立插值的 Timoshenko 梁；默认关闭时 assembleMassMatrix3D 仍走原路径。
inline Eigen::Matrix<double, 12, 12> beam3DTimoshenkoMassMatrix3D(
    const Model3D& m, const Element3D& e, double L) {
    const double rhoA = e.dens * e.A + e.addmass;
    const double rhoIx = e.dens * (e.Iy + e.Iz);
    const double rhoIy = e.dens * e.Iy;
    const double rhoIz = e.dens * e.Iz;
    Eigen::Matrix<double, 12, 12> M = Eigen::Matrix<double, 12, 12>::Zero();
    const double ct = L / 6.0;
    const auto addPair = [&](int i, int j, double rho) {
        M(i, i) += 2.0 * ct * rho; M(i, j) += ct * rho;
        M(j, i) += ct * rho;       M(j, j) += 2.0 * ct * rho;
    };
    addPair(0, 6, rhoA); addPair(1, 7, rhoA); addPair(2, 8, rhoA);
    addPair(3, 9, rhoIx); addPair(4, 10, rhoIy); addPair(5, 11, rhoIz);
    (void)m;
    return M;
}

// 与二维 creepCoefficientAt 的简化曲线相同。t≤t0 时 φ=0。
// 多龄期取相邻阶段的差值，不把从加载日起的整段 φ 一次乘到后来才加上的应力上。
// hMm 是构件自己的理论厚度。模型写了 creepH 时全桥用那一个数。
inline double creepCoefficientAt3D(const Model3D& m, double timeDays,
                                    double hMm = 0.0, double t0Override = 0.0) {
    const double h = m.creepH > 0.0 ? m.creepH : hMm;
    const double t0 = t0Override > 0.0 ? t0Override : m.creepT0;
    double phi0 = m.creepPhi0;
    double betaH = m.creepBetaH;
    double power = m.creepPower;
    if (m.creepRh > 0.0 && h > 0.0 && m.creepFcm > 0.0) {
        const Jtg3362Creep c = jtg3362NominalCreep(
            m.creepRh, h, m.creepFcm, t0);
        phi0 = c.phi0;
        betaH = c.betaH;
        power = 0.3;
    }
    if (phi0 <= 0.0) return 0.0;
    const double dt = std::max(0.0, timeDays - t0);
    const double den = betaH + dt;
    if (den <= 0.0) return 0.0;
    return phi0 * std::pow(dt / den, power);
}

// B2c：κ0 单元在阶段 t 的徐变系数 φ(t,tκ)。未开耦合 / 非 κ0 单元 / 非阶段解
// 一律回退到 m.creepPhi，保证既有算例与静态 χφ 锚点逐位不变。
inline double creepPhiForElement3D(const Model3D& m, const Element3D& e) {
    if (!m.k0CreepCouple) return m.creepPhi;
    if (e.k0y == 0.0 && e.k0z == 0.0) return m.creepPhi;
    if (!(m.stageTime > 0.0)) return m.creepPhi;
    const double t0 = e.k0Age > 0.0 ? e.k0Age
                    : (m.k0CreepT > 0.0 ? m.k0CreepT : m.creepT0);
    return creepCoefficientAt3D(m, m.stageTime, e.hTheory, t0);
}

// 与 κ0 等效固端矩、装配刚度共用的唯一 Eeff 入口。
inline double effectiveModulus3D(const Model3D& m, const Element3D& e) {
    const double phi = creepPhiForElement3D(m, e);
    return e.E / (1.0 + m.creepChi * phi);
}

// B2c：耦合阶段的 Δφκ = φ(t,tκ) − φ(t_prev,tκ)。tκ 取单元 K0T → 模型 K0T → creepT0。
// 未开耦合返回 0，让调用方继续用原 DPHI 口径，旧算例逐位不变。
inline double creepDphiForElement3D(const Model3D& m, const Element3D& e,
                                    double timeNow, double timePrev) {
    if (!m.k0CreepCouple || !(timeNow > 0.0)) return 0.0;
    const double t0 = e.k0Age > 0.0 ? e.k0Age
                    : (m.k0CreepT > 0.0 ? m.k0CreepT : m.creepT0);
    const double phiNow = creepCoefficientAt3D(m, timeNow, e.hTheory, t0);
    const double phiPrev = timePrev > 0.0
                         ? creepCoefficientAt3D(m, timePrev, e.hTheory, t0) : 0.0;
    return std::max(0.0, phiNow - phiPrev);
}

// ==================== 自由度映射 ====================
//
// 按节点分配自由度数：
//   - 与 BEAM 单元相连的节点：6 个自由度 [u,v,w,θx,θy,θz]
//   - 仅由轴向单元（TRUSS/CABLE/STRUT）连接的节点：3 个平动自由度
//
// 旧实现用"只要存在一个 BEAM 就给所有节点 6 个自由度"的一刀切方式，
// 会让纯桁架节点产生恒为零的转动自由度行/列，导致总体矩阵奇异。
using DofMap3D = DofMap;   // 统一自由度映射见 fem.hpp

inline DofMap3D buildDofMap3D(const Model3D& m) {
    DofMap3D dm;
    std::map<int, int> need;
    for (const auto& [id, x] : m.nodes) need[id] = 3;
    for (const auto& e : m.elements) {
        if (!m.nodes.count(e.n1) || !m.nodes.count(e.n2)) continue;
        if (e.type == "BEAM") {
            need[e.n1] = std::max(need[e.n1], 6);
            need[e.n2] = std::max(need[e.n2], 6);
        } else if (e.type == "BEAM7") {
            need[e.n1] = 7;   // 6 + 翘曲自由度 φ
            need[e.n2] = 7;
        } else if (isDiscrete3D(e) && e.edof > 3) {
            need[e.n1] = std::max(need[e.n1], 6);
            need[e.n2] = std::max(need[e.n2], 6);
        }
    }
    int start = 0;
    for (const auto& [id, x] : m.nodes) {
        dm.index[id] = static_cast<int>(dm.nodeIds.size());
        dm.nodeIds.push_back(id);
        dm.dofStart.push_back(start);
        dm.dofCount.push_back(need[id]);
        start += need[id];
    }
    dm.nDofs = start;
    return dm;
}

// 单元全局自由度编号：梁 12 个、BEAM7 14 个、轴向单元 6 个（各取前 3 个平动自由度）。
inline std::vector<int> elementGdofs3D(const DofMap3D& dm, const Element3D& e) {
    std::vector<int> g;
    if (e.type == "BEAM") {
        g.resize(12);
        for (int k = 0; k < 6; ++k) {
            g[k]     = dm.dof(e.n1, k);
            g[6 + k] = dm.dof(e.n2, k);
        }
    } else if (e.type == "BEAM7") {
        g.resize(14);
        for (int k = 0; k < 7; ++k) {
            g[k]      = dm.dof(e.n1, k);
            g[7 + k]  = dm.dof(e.n2, k);
        }
    } else if (e.type == "SPRING" || e.type == "DAMP" || e.type == "INERTER") {
        g.resize(2);
        g[0] = dm.dof(e.n1, e.edof - 1);
        g[1] = dm.dof(e.n2, e.edof - 1);
    } else if (e.type == "MASS") {
        if (e.edof == 0) {
            g.resize(3);
            for (int k = 0; k < 3; ++k) g[k] = dm.dof(e.n1, k);
        } else {
            g.resize(1);
            g[0] = dm.dof(e.n1, e.edof - 1);
        }
    } else {
        g.resize(6);
        for (int k = 0; k < 3; ++k) {
            g[k]     = dm.dof(e.n1, k);
            g[3 + k] = dm.dof(e.n2, k);
        }
    }
    return g;
}

inline std::vector<double> toStdVec(const Eigen::VectorXd& v) {
    return std::vector<double>(v.data(), v.data() + v.size());
}

} // namespace fem
