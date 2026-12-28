// ============================================================
// curvature_cr_probe.cpp —— 共转列式无应力曲率（B5）文件驱动探针
//
// 目的：把 fem_3d_nl.hpp 中新增的 CRElemData::k0y/k0z 暴露成机器可读
// 输出，交给 tests/benchmark/curvature_cr_3d/ 做闭式圆弧锚点与
// χφ 同源校验。力学完全复用 solveModel3DStagesNonlinear()，
// 本文件不重写任何单元公式。
//
// 输入：带 *STAGE 的普通 3D .dat（K0Z=/K0Y= 写在 *EN 行，同线性链）
// 输出：
//   CONVERGED=<0|1> NSTAGES=<n>
//   [U]
//   node dof value       （dof=1..6，含转角，不同于 example_3d_stage_nl 只写平动）
//   [BEAM]
//   eid end N Vy Vz T My Mz
//   [END]
//
// 用法：curvature_cr_probe.exe <model.dat> <out.txt>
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
        std::cerr << "用法: curvature_cr_probe <model.dat> <out.txt>\n";
        return 2;
    }
    try {
        const Model3D m = readModel3D(argv[1]);
        NonlinearOptions3D nl;
        nl.loadSteps = 8;
        nl.maxIter = 40;
        const auto stages = solveModel3DStagesNonlinear(m, nl);
        if (stages.empty()) throw std::runtime_error("没有施工阶段结果");
        const NLStageResult3D& row = stages.back();

        std::ofstream out(argv[2]);
        if (!out) throw std::runtime_error(std::string("无法写出 ") + argv[2]);
        out << std::setprecision(17);
        out << "CONVERGED=" << (row.converged ? 1 : 0)
            << " NSTAGES=" << stages.size() << "\n";
        out << "[U]\n";
        for (std::size_t i = 0; i < row.dm.nodeIds.size(); ++i) {
            const int node = row.dm.nodeIds[i];
            for (int k = 0; k < 6; ++k) {
                const int d = row.dm.dofStart[i] + k;
                if (d < 0 || d >= static_cast<int>(row.u.size())) continue;
                out << node << " " << (k + 1) << " " << row.u[d] << "\n";
            }
        }
        out << "[BEAM]\n";
        for (const auto& [eid, ends] : row.beamEnds) {
            const BeamEnd3D* pair[2] = {&ends.first, &ends.second};
            for (int end = 0; end < 2; ++end) {
                const BeamEnd3D& f = *pair[end];
                out << eid << " " << (end + 1) << " "
                    << f.N << " " << f.Vy << " " << f.Vz << " "
                    << f.T << " " << f.My << " " << f.Mz << "\n";
            }
        }
        out << "[END]\n";
        std::cout << "wrote " << argv[2] << " converged=" << (row.converged ? 1 : 0) << "\n";
        return row.converged ? 0 : 3;
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
