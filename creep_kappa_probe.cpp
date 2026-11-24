// ============================================================
// creep_kappa_probe.cpp —— B2c：dφ-κ0 龄期松弛耦合文件驱动探针
//
// 复用 solveModel3DStagesNonlinear()，不重写任何力学公式。
// 输出每个阶段的转角/位移、κ0 单元的 φκ 与 Eeff，交给
// tests/benchmark/creep_kappa_3d/ 做龄期增量两步解析解核验。
//
// 用法：creep_kappa_probe.exe <model.dat> <out.txt>
// ============================================================
#include "fem_3d_nl.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace fem;

int main(int argc, char** argv) {
    setupConsoleUTF8();
    if (argc < 3) {
        std::cerr << "用法: creep_kappa_probe <model.dat> <out.txt>\n";
        return 2;
    }
    try {
        const Model3D m = readModel3D(argv[1]);
        NonlinearOptions3D nl;
        nl.loadSteps = 8;
        nl.maxIter = 40;
        const auto stages = solveModel3DStagesNonlinear(m, nl);
        if (stages.empty()) throw std::runtime_error("没有施工阶段结果");

        std::ofstream out(argv[2]);
        if (!out) throw std::runtime_error(std::string("无法写出 ") + argv[2]);
        out << std::setprecision(17);
        const bool allOk = stages.back().converged;
        out << "CONVERGED=" << (allOk ? 1 : 0)
            << " NSTAGES=" << stages.size() << "\n";

        out << "[STAGE]\n";
        for (const auto& row : stages)
            out << row.id << " TIME=" << row.model.stageTime
                << " CONVERGED=" << (row.converged ? 1 : 0) << "\n";

        out << "[U]\n";
        for (const auto& row : stages) {
            for (std::size_t i = 0; i < row.dm.nodeIds.size(); ++i) {
                const int node = row.dm.nodeIds[i];
                for (int k = 0; k < 6; ++k) {
                    const int d = row.dm.dofStart[i] + k;
                    if (d < 0 || d >= static_cast<int>(row.u.size())) continue;
                    out << row.id << " " << node << " " << (k + 1) << " "
                        << row.u[d] << "\n";
                }
            }
        }

        out << "[EEFF]\n";
        for (const auto& row : stages) {
            for (const auto& e : row.model.elements) {
                if (e.k0y == 0.0 && e.k0z == 0.0) continue;
                const double phi = creepPhiForElement3D(row.model, e);
                const double dphi = creepDphiForElement3D(
                    row.model, e, row.model.stageTime, row.model.creepPrevTime);
                out << row.id << " " << e.id
                    << " PHI=" << phi << " DPHI=" << dphi
                    << " EEFF=" << effectiveModulus3D(row.model, e)
                    << " K0Z=" << e.k0z << "\n";
            }
        }
        out << "[END]\n";
        std::cout << "wrote " << argv[2] << " converged=" << (allOk ? 1 : 0) << "\n";
        return allOk ? 0 : 3;
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
