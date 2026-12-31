#pragma once

// B-6d 内核主线：*STAGE BOND=1 的「stage bond slip」段共享写出。
// example_3d_grillage.exe 与 fem_eigen_c.dll 共用同一函数，保证段头、列序、
// 精度逐字节一致；未开启 BOND=1 时什么都不写，既有算例逐位不变。
#include "fem_3d_stages.hpp"

#include <cstddef>
#include <iomanip>
#include <ostream>
#include <vector>

namespace fem {

inline void write_stage_bond_slip(
    std::ostream& out, const std::vector<StageResult3D>& stages) {
    bool any = false;
    for (const auto& sr : stages)
        if (!sr.bondSlip.empty()) { any = true; break; }
    if (!any) return;
    auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
    out << "stage bond slip\n";
    const std::streamsize oldPrec = out.precision();
    out << std::setprecision(12);
    for (const auto& sr : stages) {
        for (const auto& r : sr.bondSlip) {
            out << "STAGE" << r.stage << " E" << r.elem
                << " RHOCR=" << nz(r.rhoCr)
                << " SLIP=" << nz(r.slip)
                << " ETA=" << nz(r.eta)
                << " SIGMAP=" << nz(r.sigmaP)
                << " EAP=" << nz(r.eAp)
                << " EAP_EFF=" << nz(r.eApEff)
                << " EIYP_EFF=" << nz(r.eiYpEff)
                << " EA=" << nz(r.EA)
                << " EIY=" << nz(r.EIy);
            if (r.lateral) {
                out << " EIZP_EFF=" << nz(r.eiZpEff)
                    << " GJP_EFF=" << nz(r.gjPeff)
                    << " EIZ=" << nz(r.EIz)
                    << " GJ=" << nz(r.GJ);
            }
            // B-6e：仅 CRACKHIST=1 的阶段行追加累计开裂比列；默认（无
            // CRACKHIST）行不追加，B-6d 冻结输出逐字节不变。
            if (r.crackHist)
                out << " RHOHIST=" << nz(r.rhoHist);
            out << " ITER=" << r.iters
                << " CONV=" << (r.converged ? 1 : 0)
                << " T=";
            if (r.tendons.empty()) out << "0";
            for (std::size_t k = 0; k < r.tendons.size(); ++k) {
                if (k) out << ",";
                out << r.tendons[k];
            }
            out << "\n";
        }
    }
    out.precision(oldPrec);
}

}  // namespace fem
