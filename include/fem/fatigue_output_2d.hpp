#pragma once

// [FATIGUE2D] 段：2D 施工阶段循环退化（opt-in *STAGE FATIGUE=1 + *FATIGUE2D）
// 的逐单元损伤与折减后模量明细。
//
// 由 example_stage.exe --fatigue-detail 与 C ABI fem_eigen_c_solve_2d_stage
// 共用写出（<stem>.stage.fatigue.txt），两出口逐字节一致。默认（无 FATIGUE=1
// 阶段）不写该文件；若显式请求而模型没有疲劳阶段，只输出 ERROR + NOTE，
// 不摆零值行。

#include "fem_2d.hpp"

#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace fem {

inline std::string formatStageFatigueSection2D(const std::vector<StageResult>& stages) {
    std::ostringstream ss;
    ss << "[FATIGUE2D]\n";
    std::size_t nRows = 0;
    for (const auto& sr : stages) nRows += sr.fatigue.size();
    if (nRows == 0) {
        ss << "ERROR=no_stage_fatigue\n";
        ss << "NOTE=本次没有任何 *STAGE FATIGUE=1 阶段的疲劳退化明细（未启用或"
              "模型中不存在该开关）；内核不输出零值行，不把未启用阶段当作 D=0 统计。\n";
        return ss.str();
    }
    ss << "SCHEMA=bridgestudio.fatigue_kernel_2d BASIS=2d_stage NROW=" << nRows << "\n";
    ss << "NOTE=2D 施工阶段循环退化（opt-in *STAGE FATIGUE=1 + *FATIGUE2D）逐单元明细："
          "DAMAGE_STAGE=本阶段 Miner 线性损伤 D=Σn_i/N_i（S-N 曲线由输入显式给出），"
          "DAMAGE_TOTAL=累计损伤，E_BASE=折减前模量（Pa），E_EFF=E_BASE·(1−DAMAGE_TOTAL)。"
          "这是唯象刚度折减，不构成规范疲劳验算通过判定；未含平均应力修正、次序效应、"
          "裂纹扩展与钢筋连接细节。\n";
    ss << std::setprecision(12);
    for (const auto& sr : stages) {
        for (const auto& r : sr.fatigue) {
            ss << "STAGE" << sr.stage << " E" << r.elem
               << " DAMAGE_STAGE=" << r.damageStage
               << " DAMAGE_TOTAL=" << r.damageTotal
               << " E_BASE=" << r.eBase
               << " E_EFF=" << r.eEff
               << "\n";
        }
    }
    return ss.str();
}

}  // namespace fem
