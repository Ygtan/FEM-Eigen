#pragma once

// B-6d 内核主线：3D 预应力混凝土施工阶段「粘结滑移—开裂本构耦合」。
//
// 定位：把已有的 section.hpp 混凝土纤维受拉开裂本构（MATKIND=CONCRETE /
// MATFT=，与 fem_3d_nl_cr.hpp::crMakeElemData 同源）与 B-6b/B-6c 组合截面
// 协同刚度（*STAGE COUPLE=1）耦合起来，形成逐阶段、逐单元的粘结传递效率 η：
//
//   1) 由本阶段位移反算梁端局部变形，得截面纤维应变 ε = ε0 − κz·y + κy·z；
//   2) 与 CR 纤维梁同源的 Gauss 矩形纤维按 materialStress(CONCRETE, ft) 判定，
//      统计受拉开裂退出（Et=0 且 ε>0）的纤维面积比 ρcr；
//   3) 钢束—混凝土平均相对滑移  s = Lb · ρcr · (σp / Ep)，
//      其中 σp = ΣPe / ΣAp 为本阶段该单元活跃束的有效应力，Lb 为特征传递长度；
//   4) 双线性粘结退化（唯象折减，非 3D 实体粘结单元）：
//        s <= s0 : η = 1                  （未达峰值滑移，粘结完好）
//        s0< s<su: η = (su − s)/(su − s0) （线性软化）
//        s >= su : η = 0                  （完全退粘，钢束刚度不再协同）
//      以 η 折减钢束对组合截面 EA / EIy / EIz / GJ 的贡献并固定点迭代至收敛。
//
// 款项边界（如实披露）：唯象平均滑移折减；B-6e opt-in（*STAGE CRACKHIST=1）
// 提供**累计裂缝历史**——受拉开裂不可逆，跨阶段消费 ρ 包络（ρ_hist=max(
// 此前包络, 本阶段即时 ρ)）计算滑移与 η，近似覆盖「重复作用不愈合」的
// 保守效应；不含疲劳 S-N 循环退化、钢筋箍筋屈服、裂缝间张力 stiffening
// 的 3D 实体场、惯性积耦合 ⟨ey·ez⟩、钢束自身极惯性与 BEAM7 翘曲 Iw。
// 默认 BOND=0 时整条链路不执行，既有算例逐位不变。

#include "fem_3d_model.hpp"
#include "section.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

struct StageBondSlip3D {
    int stage = 0;
    int elem = 0;
    double rhoCr = 0.0;       // 本阶段即时受拉开裂纤维面积比（0..1，两端截面平均）
    double rhoHist = 0.0;     // 累计开裂比 max(此前阶段包络, rhoCr)；仅
                              // CRACKHIST=1 的阶段行有效（crackHist=true）
    bool crackHist = false;   // 本阶段是否启用累计裂缝历史（CRACKHIST=1）
    double slip = 0.0;        // 平均相对滑移 s（m）
    double eta = 1.0;         // 粘结传递效率 η = τ(s)/τmax（0..1）
    double sigmaP = 0.0;      // 本单元活跃束有效应力 ΣPe/ΣAp（Pa）
    double eAp = 0.0;         // 折减前 ΣEp·Ap（N）
    double eApEff = 0.0;      // 折减后 η·ΣEp·Ap（N）
    double eiYpEff = 0.0;     // 折减后 η·ΣEp·Ap·⟨ez²⟩（N·m²）
    double EA = 0.0;          // Eeff·A + eApEff（N）
    double EIy = 0.0;         // Eeff·Iy + eiYpEff（N·m²）
    bool lateral = false;     // 本阶段存在显式水平偏心束
    double eiZpEff = 0.0;     // 折减后 η·ΣEp·Ap·⟨ey²⟩（N·m²）
    double gjPeff = 0.0;      // 折减后 η·ΣEp·Ap·⟨ey²+ez²⟩（N·m²）
    double EIz = 0.0;         // Eeff·Iz + eiZpEff（N·m²）
    double GJ = 0.0;          // θ·G·J + gjPeff（N·m²）
    int iters = 0;            // 固定点迭代次数
    bool converged = false;   // 是否在最大迭代步内收敛
    std::vector<std::string> tendons;  // 本单元活跃束（张拉阶段:束号）
};

// 与 fem_3d_nl_cr.hpp::crMakeElemData 同源的等效矩形 Gauss 纤维开裂比。
// 要求 matKind=="CONCRETE" 且 matFt>0；否则返回 0（不判定开裂）。
inline double pscCrackedFiberRatio3D(const Element3D& e, double Eeff,
                                     double eps0, double kz, double ky) {
    if (e.matKind != "CONCRETE" || !(e.matFt > 0.0)
            || !(e.A > 0.0) || !(e.Iy > 0.0) || !(e.Iz > 0.0)
            || !(Eeff > 0.0))
        return 0.0;
    const int nfy = e.matNfy > 0 ? e.matNfy : 8;
    const int nfz = e.matNfz > 0 ? e.matNfz : 4;
    const double h = std::sqrt(12.0 * e.Iz / e.A);
    const double b = std::sqrt(12.0 * e.Iy / e.A);
    const auto ry = gaussLegendreRule(nfy);
    const auto rz = gaussLegendreRule(nfz);
    const double halfA = 0.25 * h * b;
    const MaterialModel mm{Eeff, 1e300, e.matFt, "CONCRETE"};
    double cracked = 0.0, total = 0.0;
    for (const auto& gy : ry) {
        const double y = 0.5 * h * gy.first;
        for (const auto& gz : rz) {
            const double z = 0.5 * b * gz.first;
            const double area = halfA * gy.second * gz.second;
            const double eps = eps0 - kz * y + ky * z;
            const auto sr = materialStress(mm, eps);
            total += area;
            if (sr.second == 0.0 && eps > 0.0) cracked += area;
        }
    }
    return total > 0.0 ? cracked / total : 0.0;
}

// 双线性粘结滑移退化：0 < s0 < su 时给出 η ∈ [0,1]。
inline double pscBondEfficiency3D(double s, double s0, double su) {
    if (!(s0 > 0.0) || !(su > s0) || !std::isfinite(s0) || !std::isfinite(su))
        throw std::runtime_error("BOND=1 需要 0 < BONDS0 < BONDSU 且为有限数");
    if (!std::isfinite(s) || s < 0.0)
        throw std::runtime_error("BOND=1 的相对滑移非有限或为负");
    if (s <= s0) return 1.0;
    if (s >= su) return 0.0;
    return (su - s) / (su - s0);
}

}  // namespace fem
