#pragma once
// 2D 车道活载完整状态影响线（opt-in）。
//
// 与 3D `compute3DLiveBeamStateInfluences()` 同口径：对同一组车道位置单位
// 集中力，同时提取每个 BEAM 两端的 N / My / Vz 影响线，供 BridgeStudio 生成
// 同加载布置下的完整 EffectState；不把不同位置的 N/My/Vz 边际极值拼成伪并发。
// 仅支持线性静力模型与 METHOD=LINEAR 车道；非线性模型显式拒绝。

#include "fem_2d.hpp"

#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

struct LiveStateLane2D {
    int index = 0;
    std::vector<int> nodes;
    std::vector<double> weights;
    double q = 0.0, p = 0.0, impact = 1.0, factor = 1.0;
};

struct LiveStateInfluence2D {
    int lane = 0, elem = 0, end = 1;
    std::vector<double> N, My, Vz;
};

struct LiveStateData2D {
    std::vector<LiveStateLane2D> lanes;
    std::vector<LiveStateInfluence2D> influences;
};

// 实现放在 fem_2d.cpp（与 ReusableSolver 同一编译单元，避免 CHOLMOD 头文件
// 是否可见造成的类布局/ODR 差异）；本头只暴露数据结构与纯文本格式化。
LiveStateData2D compute2DLiveBeamStateInfluences(const Model2D& m, SolverType type);

inline std::string format2DLiveStateInfluenceText(const LiveStateData2D& data) {
    std::ostringstream out;
    out << std::setprecision(12);
    out << "live state influence\n";
    out << "schema=bridgestudio.live_state_influence\n";
    out << "schema_version=1\n";
    out << "basis=linear_elastic_2d_lane_model\n";
    out << "lane_count=" << data.lanes.size() << "\n";
    auto writeVec = [&](const std::vector<double>& v) {
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i) out << ',';
            out << (v[i] == 0.0 ? 0.0 : v[i]);
        }
    };
    for (const auto& lane : data.lanes) {
        out << "L" << lane.index << " npos=" << lane.nodes.size()
            << " q=" << lane.q << " p=" << lane.p
            << " impact=" << lane.impact << " reduction=1 lane_count=1"
            << " eccentricity=1 factor=" << lane.factor << " weights=";
        writeVec(lane.weights);
        out << "\n";
    }
    for (const auto& row : data.influences) {
        out << "T " << row.lane << " E" << row.elem << ' '
            << (row.end == 1 ? 'i' : 'j') << " N=";
        writeVec(row.N);
        out << " My="; writeVec(row.My);
        out << " Vz="; writeVec(row.Vz);
        out << "\n";
    }
    out << "end\n";
    return out.str();
}

} // namespace fem
