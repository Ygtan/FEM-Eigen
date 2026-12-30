#pragma once

// B-6b 内核主线：*STAGE COUPLE=1 的「stage section stiffness」段共享写出。
// example_3d_grillage.exe 与 fem_eigen_c.dll 共用同一函数，保证段头、列序、
// 精度逐字节一致；未开启 COUPLE=1 时什么都不写，既有算例逐位不变。
#include "fem_3d_stages.hpp"

#include <cstddef>
#include <iomanip>
#include <ostream>
#include <vector>

namespace fem {

inline void write_stage_section_stiffness(
    std::ostream& out, const std::vector<StageResult3D>& stages) {
    bool any = false;
    for (const auto& sr : stages)
        if (!sr.sectionStiffness.empty()) { any = true; break; }
    if (!any) return;
    auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
    out << "stage section stiffness\n";
    const std::streamsize oldPrec = out.precision();
    out << std::setprecision(12);
    for (const auto& sr : stages) {
        for (const auto& r : sr.sectionStiffness) {
            out << "STAGE" << r.stage << " E" << r.elem
                << " Eeff=" << nz(r.Eeff)
                << " A=" << nz(r.A)
                << " IY=" << nz(r.Iy)
                << " EAC=" << nz(r.EAc)
                << " EIYC=" << nz(r.EIyc)
                << " EAP=" << nz(r.EAp)
                << " EIYP=" << nz(r.EIyp)
                << " EA=" << nz(r.EA)
                << " EIY=" << nz(r.EIy)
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
