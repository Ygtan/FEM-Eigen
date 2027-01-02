#pragma once

// 2D 施工阶段结果文本（<stem>_stages.txt）的统一格式化。
// 由 example_stage.exe 与 C ABI fem_eigen_c_solve_2d_stage 共用，保证两出口
// 写出的阶段文本逐字节一致；格式与旧 example_stage.cpp::writeStageResults
// 完全相同（不改既有算例输出）。

#include "fem_2d.hpp"

#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace fem {

inline std::string formatStageResults2D(const Model2D& model,
                                       const std::vector<StageResult>& stages) {
    std::ostringstream out;
    out << std::setprecision(12);
    out << "# 施工阶段正装分析结果\n";
    out << "# 模型: " << (model.title.empty() ? "未命名" : model.title) << "\n\n";

    for (const auto& sr : stages) {
        out << "STAGE " << sr.stage << "\n";
        out << "节点位移\n节点\tu\tv\ttheta\n";
        std::map<int, int> index;
        int n = 0;
        for (const auto& [id, c] : model.nodes) index[id] = n++;
        for (const auto& [id, c] : model.nodes) {
            const int d = 3 * index[id];
            out << id << '\t' << sr.U(d) << '\t' << sr.U(d + 1)
                << '\t' << sr.U(d + 2) << '\n';
        }

        out << "单元内力\n单元\t类型\tN1\tN2\tV1\tM1\tV2\tM2\n";
        for (const auto& f : sr.forces) {
            if (isRigid(f.type)) continue;
            out << f.id << '\t' << f.type << '\t' << f.N1 << '\t' << f.N2;
            if (f.type == "BEAM")
                out << '\t' << f.V1 << '\t' << f.M1 << '\t' << f.V2 << '\t' << f.M2;
            else
                out << "\t0\t0\t0\t0";
            out << '\n';
        }
        out << "\n";
    }
    return out.str();
}

}  // namespace fem
