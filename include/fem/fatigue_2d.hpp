#pragma once

// 2D 疲劳循环退化（opt-in：*STAGE FATIGUE=1 + *FATIGUE2D）。
//
// 定位：2D 静力/施工阶段求解的**唯象循环退化**——按显式应力谱档与显式
// S-N 曲线做 Palmgren-Miner 线性累积损伤
//
//     D = Σ_i n_i / N_i,    E_eff = E · (1 − D)
//
// 再由阶段求解器把 E_eff 代回单元刚度做重分布。它不是规范疲劳验算，也不
// 是开裂/塑性本构：D 由使用方在 .dat 里显式给出（Δσ 与 n 都来自外部，
// 内核不预测交通谱、不生成 S-N 曲线取值）。
//
// S-N 口径与 BridgeStudio `fatigue_sn.SNCurve` 同源（两段折线 + 可选截止限）：
//
//   Δσ ≥ Δσ_D          : N = N_C · (Δσ_C / Δσ)^m
//   Δσ_L ≤ Δσ < Δσ_D   : N = N_D · (Δσ_D / Δσ)^m_beyond
//   Δσ < Δσ_L          : 无限寿命（不计损伤；该档 n 照记，D 不增加）
//
// 未给 Δσ_D 时退化为单段 N = N_C·(Δσ_C/Δσ)^m（仍受 Δσ_L 截止限约束）。
// 应力单位一律为 Pa（与模型 E、*ELEMENT 应力输出一致）。
//
// 默认（不写 *FATIGUE2D、阶段不带 FATIGUE=1）整条链路不执行，既有算例的
// 读入、求解与输出逐位不变。

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

// 2D 疲劳 S-N 曲线（显式参数，不内置任何材料/细节类别取值）。
struct FatigueSNCurve2D {
    double sigmaC = 0.0;   // Δσ_C（Pa），必填且 > 0
    double m = 0.0;        // 第一段斜率，必填且 > 0
    double nC = 2.0e6;     // 对应 Δσ_C 的循环数（默认 2e6，与 SNCurve 一致）
    bool hasKnee = false;  // 是否给第二段折点 Δσ_D / N_D / m_beyond
    double sigmaD = 0.0;   // Δσ_D（Pa），0 < Δσ_D ≤ Δσ_C
    double nD = 0.0;       // 对应 Δσ_D 的循环数，须与 N_C·(Δσ_C/Δσ_D)^m 自洽
    double mBeyond = 0.0;  // 第二段斜率
    bool hasLimit = false; // 是否给疲劳截止限 Δσ_L
    double sigmaL = 0.0;   // Δσ_L（Pa），0 < Δσ_L ≤ (Δσ_D 或 Δσ_C)
};

// 一个应力谱档：应力幅 Δσ（Pa）与循环次数 n（次）。
struct FatigueBin2D {
    double deltaSigma = 0.0;
    double n = 0.0;
};

// 单个应力幅对应的破坏循环数 N；Δσ < Δσ_L 返回 +inf（无限寿命）。
inline double fatigueCyclesToFailure2D(const FatigueSNCurve2D& c, double dsig) {
    if (!(dsig > 0.0) || !std::isfinite(dsig))
        throw std::runtime_error("疲劳应力幅 Δσ 必须为正有限值");
    if (!(c.sigmaC > 0.0) || !(c.m > 0.0) || !(c.nC > 0.0))
        throw std::runtime_error("疲劳 S-N 曲线参数非法：需要 σ_C>0、m>0、N_C>0");
    if (c.hasLimit && dsig < c.sigmaL)
        return std::numeric_limits<double>::infinity();
    double N = 0.0;
    if (c.hasKnee && dsig < c.sigmaD) {
        N = c.nD * std::pow(c.sigmaD / dsig, c.mBeyond);
    } else {
        N = c.nC * std::pow(c.sigmaC / dsig, c.m);
    }
    if (!std::isfinite(N)) return std::numeric_limits<double>::infinity();
    return N;
}

// Palmgren-Miner 线性累积损伤 D = Σ n_i / N_i（无限寿命档不计损伤）。
inline double fatigueDamage2D(const FatigueSNCurve2D& c,
                              const std::vector<FatigueBin2D>& bins) {
    double D = 0.0;
    for (const auto& b : bins) {
        if (!(b.n >= 0.0) || !std::isfinite(b.n))
            throw std::runtime_error("疲劳谱档循环次数 n 必须为非负有限值");
        const double N = fatigueCyclesToFailure2D(c, b.deltaSigma);
        if (std::isfinite(N) && N > 0.0) D += b.n / N;
    }
    return D;
}

}  // namespace fem
