#pragma once
// 日照温度梯度共享积分层（2D / 3D 共用）。
//
// 规范折线（JTG D60-2015 §4.3.12 一类）：
//   z=0（顶面）：T1
//   z=A（默认 0.10 m）：T2
//   z=B：0（B<=0 时取截面高 H）
//   z>B：0
// z 自截面顶面向下为正。
//
// 截面宽度剖面 *TEMP_SECTION 由 (z, width) 控制点给出；相邻同 z 点表示突变
// （例如箱梁顶板在 z=tf 从全宽跳至两腹板宽）。若调用方未提供宽度剖面，
// 退化为等效矩形宽度 b=A_sec/H（A_sec 为截面积，兼容历史 *TEMP_PROFILE 行为）。
//
// 弯矩参考轴：绕宽度剖面形心 yc = H/2 - zc（zc 为自顶面向下的形心深度）。
// 无 *TEMP_SECTION 时退化为等效矩形、形心即几何中心 H/2，与历史 400 中点积分
// 实现等价；有非对称 *TEMP_SECTION 时形心偏离 H/2，热弯矩按
// M = Eα∫b(z)T(z)(y-yc)dz 取，使轴力作用线与形心一致、N/M 自平衡。

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

struct TempSectionPoint {
    double z = 0.0;       // 自顶面向下的深度 (m)
    double width = 0.0;   // 该深度处的截面有效宽度 (m)
};

struct TempProfileResult {
    double N = 0.0;       // 热轴力（拉为正）
    double M = 0.0;       // 绕水平轴的弯矩（顶面受热为正，对应局部 +y 转角约束力矩）
    double area = 0.0;    // 宽度剖面面积（无剖面时为传入的 A）
    double zCentroid = 0.0;  // 宽度剖面形心自顶面向下的深度
};

struct TempWidthInterval {
    double z0 = 0.0, z1 = 0.0;
    double w0 = 0.0, w1 = 0.0;
};

inline double tempProfileB(double B, double H) {
    if (!(H > 0.0) || !std::isfinite(H))
        throw std::runtime_error("TEMP_PROFILE 需要正的有限梁高 H");
    if (!std::isfinite(B))
        throw std::runtime_error("TEMP_PROFILE 的 B 必须为有限数");
    return (B <= 0.0 || B > H) ? H : B;
}

inline double tempProfileAtDepth(double T1, double T2, double A, double B,
                                 double H, double z) {
    const double B0 = tempProfileB(B, H);
    if (A <= 0.0)
        throw std::runtime_error("TEMP_PROFILE A 必须大于 0");
    if (B0 < A)
        throw std::runtime_error("TEMP_PROFILE B 不能小于 A");
    if (z <= 0.0) return T1;
    if (z <= A) return T1 + (T2 - T1) * (z / A);
    if (z <= B0 && B0 > A) return T2 * (B0 - z) / (B0 - A);
    return 0.0;
}

template <typename Fn>
inline void tempGauss3Integrate(double a, double b, Fn&& fn, double& acc) {
    if (!(b > a)) return;
    static const double gp = 0.77459666924148337704;  // sqrt(3/5)
    static const double w0 = 5.0 / 9.0, w1 = 8.0 / 9.0;
    const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
    const double sum = w1 * fn(mid)
                     + w0 * (fn(mid - gp * half) + fn(mid + gp * half));
    acc += half * sum;
}

// 精确积分分段线性宽度 × 分段线性温度（3 点 Gauss 对三次以下多项式精确）。
inline TempProfileResult integrateTempProfile(
        double E, double alpha, double A_sec, double H,
        double T1, double T2, double A0, double B,
        const std::vector<TempSectionPoint>* widths = nullptr) {
    if (!(H > 0.0) || !std::isfinite(H))
        throw std::runtime_error("TEMP_PROFILE 需要正的有限梁高 H");
    if (!(A0 > 0.0) || !std::isfinite(A0))
        throw std::runtime_error("TEMP_PROFILE 的 A 必须为大于 0 的有限数");
    if (!std::isfinite(T1) || !std::isfinite(T2))
        throw std::runtime_error("TEMP_PROFILE 的 T1/T2 必须为有限数");
    const double B0 = tempProfileB(B, H);
    if (B0 < A0)
        throw std::runtime_error("TEMP_PROFILE B 不能小于 A");

    std::vector<TempWidthInterval> segs;
    const double ztol = 1e-7 * std::max(1.0, H);
    if (widths && !widths->empty()) {
        const auto& w = *widths;
        if (w.size() < 2)
            throw std::runtime_error("*TEMP_SECTION 至少需要两个 (z, width) 点");
        if (std::abs(w.front().z) > ztol)
            throw std::runtime_error("*TEMP_SECTION 必须从 z=0 开始");
        if (std::abs(w.back().z - H) > ztol)
            throw std::runtime_error("*TEMP_SECTION 必须覆盖到截面高度 H");
        for (std::size_t i = 0; i < w.size(); ++i) {
            if (!std::isfinite(w[i].z) || !std::isfinite(w[i].width)
                    || w[i].width < 0.0)
                throw std::runtime_error("*TEMP_SECTION 含非有限或负宽度");
            if (i && w[i].z < w[i - 1].z - ztol)
                throw std::runtime_error("*TEMP_SECTION 的 z 必须单调不减");
        }
        for (std::size_t i = 0; i + 1 < w.size(); ++i) {
            const double z0 = w[i].z, z1 = w[i + 1].z;
            if (z1 > z0 + 1e-12) {
                if (z0 < -ztol || z1 > H + ztol)
                    throw std::runtime_error("*TEMP_SECTION 控制点超出版面高度范围");
                segs.push_back({z0, z1, w[i].width, w[i + 1].width});
            }
        }
        if (segs.empty())
            throw std::runtime_error("*TEMP_SECTION 没有正的积分区间");
    } else {
        if (!(A_sec > 0.0) || !std::isfinite(A_sec))
            throw std::runtime_error("TEMP_PROFILE 无 *TEMP_SECTION 时需要正的截面积 A");
        const double b = A_sec / H;
        segs.push_back({0.0, H, b, b});
    }

    auto widthAt = [&](const TempWidthInterval& s, double z) -> double {
        if (s.z1 <= s.z0) return 0.5 * (s.w0 + s.w1);
        const double t = std::min(1.0, std::max(0.0, (z - s.z0) / (s.z1 - s.z0)));
        return s.w0 + (s.w1 - s.w0) * t;
    };

    // 先由宽度剖面求面积与形心（自顶面向下），形心是弯矩参考点。
    double area = 0.0, zFirst = 0.0;
    for (const auto& s : segs) {
        tempGauss3Integrate(s.z0, s.z1,
            [&](double z) { return widthAt(s, z); }, area);
        tempGauss3Integrate(s.z0, s.z1,
            [&](double z) { return widthAt(s, z) * z; }, zFirst);
    }
    if (!(area > 0.0) || !std::isfinite(area))
        throw std::runtime_error("温度梯度截面宽度剖面面积非正");
    const double zc = zFirst / area;
    const double yc = 0.5 * H - zc;     // 向上为正的形心坐标

    double nInt = 0.0, mInt = 0.0;
    auto addPart = [&](const TempWidthInterval& s, double a, double b, bool hasT) {
        if (b <= a + 1e-14) return;
        tempGauss3Integrate(a, b, [&](double z) {
            const double w = widthAt(s, z);
            const double T = hasT ? tempProfileAtDepth(T1, T2, A0, B0, H, z) : 0.0;
            return w * T;
        }, nInt);
        tempGauss3Integrate(a, b, [&](double z) {
            const double w = widthAt(s, z);
            const double T = hasT ? tempProfileAtDepth(T1, T2, A0, B0, H, z) : 0.0;
            const double y = 0.5 * H - z;
            return w * T * (y - yc);
        }, mInt);
    };
    for (const auto& s : segs) {
        // 在 [z0,min(z1,A)], [max(z0,A),min(z1,B)], [max(z0,B),z1] 上积分
        const double a1 = std::min(s.z1, A0);
        if (s.z0 < a1) addPart(s, s.z0, a1, true);
        const double bStart = std::max(s.z0, A0), bEnd = std::min(s.z1, B0);
        if (bStart < bEnd) addPart(s, bStart, bEnd, true);
    }
    // 温度只在 [0,B0] 非零，以上已覆盖；其余区间 T=0 不贡献。
    return {E * alpha * nInt, E * alpha * mInt, area, zc};
}

} // namespace fem
