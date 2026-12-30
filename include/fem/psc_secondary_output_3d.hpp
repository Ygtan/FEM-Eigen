#pragma once

// B-6 内核主线：*STAGE SECONDARY=1 的「stage prestress secondary」段共享写出。
// example_3d_grillage.exe 与 fem_eigen_c.dll 共用同一函数，保证段头、列序、
// 精度逐字节一致；未开启 SECONDARY=1 时什么都不写，既有算例逐位不变。
#include "fem_3d_stages.hpp"

#include <cstddef>
#include <iomanip>
#include <ostream>
#include <vector>

namespace fem {

inline void write_stage_prestress_secondary(
    std::ostream& out, const std::vector<StageResult3D>& stages) {
    bool any = false;
    for (const auto& sr : stages)
        if (!sr.prestressSecondary.empty()) { any = true; break; }
    if (!any) return;
    auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
    auto endName = [](int end) { return end == 1 ? " i" : " j"; };
    out << "stage prestress secondary\n";
    const std::streamsize oldPrec = out.precision();
    out << std::setprecision(12);
    for (const auto& sr : stages) {
        for (const auto& r : sr.prestressSecondary) {
            out << "STAGE" << r.stage << " E" << r.elem << endName(r.end)
                << " P=";
            for (std::size_t k = 0; k < r.tendons.size(); ++k) {
                if (k) out << ",";
                out << r.tendons[k];
            }
            out << " Np=" << nz(r.Np)
                << " Mr=" << nz(r.Mr)
                << " M1=" << nz(r.M1)
                << " Mp2=" << nz(r.Mp2)
                << " PS=";
            if (r.tendons.empty()) out << "0";
            for (std::size_t k = 0; k < r.tendons.size(); ++k) {
                if (k) out << ";";
                out << r.tendons[k] << ":Pe=" << r.pe[k]
                    << ",e=" << r.ecc[k] << ",M1=" << r.m1[k];
            }
            out << "\n";
        }
    }
    out.precision(oldPrec);
}

}  // namespace fem
