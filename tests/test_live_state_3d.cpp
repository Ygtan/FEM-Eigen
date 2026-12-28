#include "fem_3d.hpp"

#include <cmath>
#include <iostream>
#include <string>

using namespace fem;

namespace {
int failures = 0;
void check(bool ok, const std::string& name) {
    std::cout << (ok ? "[PASS] " : "[FAIL] ") << name << "\n";
    if (!ok) ++failures;
}
bool close(double a, double b, double tol = 1e-10) {
    return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}
}

int main() {
    Model3D m;
    m.nodes[1] = Vec3(0, 0, 0);
    m.nodes[2] = Vec3(10, 0, 0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = 3.45e10; e.A = 0.2; e.Iy = 0.03; e.Iz = 0.02; e.J = 0.04; e.G = 1.4e10;
    m.elements.push_back(e);
    m.constraints.push_back({1, 1, 0.0, 0.0});
    m.constraints.push_back({1, 2, 0.0, 0.0});
    m.constraints.push_back({1, 3, 0.0, 0.0});
    m.constraints.push_back({1, 4, 0.0, 0.0});
    m.constraints.push_back({1, 5, 0.0, 0.0});
    m.constraints.push_back({1, 6, 0.0, 0.0});
    Model3D::Stage3D st; st.id = 1; st.activate = {1}; m.stages.push_back(st);
    Model3D::Lane3D lane;
    lane.nodes = {1, 2}; lane.q = -3000.0; lane.p = -20000.0; lane.dof = 3;
    lane.impact = 1.5; lane.reduction = 0.9; lane.laneCount = 2; lane.eccentricity = 1.1;
    m.lanes.push_back(lane);

    const LiveBeamStateData3D data = compute3DLiveBeamStateInfluences(m);
    check(data.lanes.size() == 1 && data.influences.size() == 2,
          "1 车道 × 1 梁单元 × 2 端均输出完整状态影响线");
    check(data.lanes[0].factor == 1.5 * 0.9 * 2.0 * 1.1
          && data.lanes[0].weights.size() == 2,
          "车道横向系数与梯形积分权重取自同一车道口径");

    const Model3D mc = finalStageModel3D(m);
    const LaneImpact3D imp;
    const auto env = compute3DLiveBeamEnvelope(m)[0];
    const auto& row = data.influences[0];
    const auto myEnv = envelope3DFromInfluence(mc, lane, row.My);
    const auto vzEnv = envelope3DFromInfluence(mc, lane, row.Vz);
    check(close(std::min(myEnv.first, myEnv.second), env.MyMin)
          && close(std::max(myEnv.first, myEnv.second), env.MyMax),
          "My 完整影响线与旧活载包络同值");
    check(close(std::min(vzEnv.first, vzEnv.second), env.VzMin)
          && close(std::max(vzEnv.first, vzEnv.second), env.VzMax),
          "Vz 完整影响线与旧活载包络同值");
    bool finite = row.N.size() == 2 && row.Vy.size() == 2 && row.Vz.size() == 2
               && row.T.size() == 2 && row.My.size() == 2 && row.Mz.size() == 2;
    for (std::size_t i = 0; i < row.N.size(); ++i)
        finite &= std::isfinite(row.N[i]) && std::isfinite(row.Vy[i])
               && std::isfinite(row.Vz[i]) && std::isfinite(row.T[i])
               && std::isfinite(row.My[i]) && std::isfinite(row.Mz[i]);
    check(finite && (std::abs(row.N[1]) > 0.0 || std::abs(row.My[1]) > 0.0),
          "N/Vy/Vz/T/My/Mz 六分量三维响应向量有限且非平凡");

    // 同一加载布置的直接状态值：q 仅加在 phi>0 的位置，P 加在 phi 最大位置。
    const double a = 0.3, b = -0.2, c = 0.5;
    double scalarEnv = 0.0, direct = 0.0;
    const std::vector<double> phi = {
        a * row.N[0] + b * row.My[0] + c * row.Vz[0],
        a * row.N[1] + b * row.My[1] + c * row.Vz[1]};
    const auto& w = data.lanes[0].weights;
    int pIdx = (lane.p >= 0.0)
        ? (phi[0] >= phi[1] ? 0 : 1)
        : (phi[0] <= phi[1] ? 0 : 1);
    for (std::size_t i = 0; i < phi.size(); ++i) {
        if (lane.q * phi[i] > 0.0) {
            scalarEnv += lane.q * phi[i] * w[i];
            direct += w[i] * lane.q * (a * row.N[i] + b * row.My[i] + c * row.Vz[i]);
        }
    }
    scalarEnv = (scalarEnv + lane.p * phi[pIdx]) * data.lanes[0].factor;
    direct = (direct + lane.p * (a * row.N[pIdx] + b * row.My[pIdx] + c * row.Vz[pIdx]))
           * data.lanes[0].factor;
    check(close(scalarEnv, direct),
          "同一加载布置对混合线性泛函的标量响应与完整向量投影一致");

    // 多条 *LANE_3D 各自保留独立元数据与完整影响线；内核不把多车道
    // 偷换成 lane_count 横向系数，也不自动合成联合加载状态。
    Model3D m2 = m;
    Model3D::Lane3D lane2 = lane;
    lane2.q = -4000.0; lane2.p = -30000.0;
    lane2.impact = 1.3; lane2.eccentricity = 1.2;
    m2.lanes.push_back(lane2);
    const LiveBeamStateData3D data2 = compute3DLiveBeamStateInfluences(m2);
    bool lanePairsOk = data2.influences.size() == 4;
    for (int li = 0; li < 2; ++li) {
        bool end1 = false, end2 = false;
        for (const auto& row : data2.influences) {
            if (row.lane != li) continue;
            if (row.elem == 1 && row.end == 1) end1 = true;
            if (row.elem == 1 && row.end == 2) end2 = true;
        }
        lanePairsOk = lanePairsOk && end1 && end2;
    }
    check(data2.lanes.size() == 2 && lanePairsOk,
          "2 条显式 Lane3D 各自输出 1 单元两端完整状态影响线");
    check(data2.lanes.size() == 2
          && data2.lanes[1].index == 1
          && close(data2.lanes[1].q, -4000.0)
          && close(data2.lanes[1].factor, 1.3 * 0.9 * 2.0 * 1.2),
          "多车道元数据按各自车道而非共享横向系数保存");

    // 横向 lane（DOF=2）验证 Vy/Mz，扭矩 lane（DOF=4，绕梁轴 X 的转角）验证 T；
    // 悬臂 10 m、梁端单位集中荷载下自由端位置影响线应给出单位剪力/弯矩/扭矩。
    Model3D m3;
    m3.nodes = m.nodes; m3.constraints = m.constraints; m3.elements = m.elements;
    m3.stages = m.stages;
    Model3D::Lane3D laneLat = lane, laneTor = lane;
    laneLat.dof = 2; laneLat.impact = 1.0; laneLat.reduction = 1.0;
    laneLat.laneCount = 1; laneLat.eccentricity = 1.0;
    laneTor.dof = 4; laneTor.impact = 1.0; laneTor.reduction = 1.0;
    laneTor.laneCount = 1; laneTor.eccentricity = 1.0;
    m3.lanes = {laneLat, laneTor};
    const LiveBeamStateData3D data3 = compute3DLiveBeamStateInfluences(m3);
    const LiveBeamStateInfluence3D* latRow = nullptr;
    const LiveBeamStateInfluence3D* torRow = nullptr;
    for (const auto& r : data3.influences) {
        if (r.elem != 1 || r.end != 1) continue;
        if (r.lane == 0) latRow = &r;
        if (r.lane == 1) torRow = &r;
    }
    const bool latOk = latRow && latRow->Vy.size() == 2
        && close(std::abs(latRow->Vy[1]), 1.0, 1e-6)
        && close(std::abs(latRow->Mz[1]), 10.0, 1e-6)
        && close(latRow->Vz[1], 0.0, 1e-8);
    const bool torOk = torRow && torRow->T.size() == 2
        && close(std::abs(torRow->T[1]), 1.0, 1e-6)
        && close(torRow->Vy[1], 0.0, 1e-8);
    check(data3.influences.size() == 4 && latOk && torOk,
          "横向车道输出 Vy/Mz、扭矩车道输出 T 且与单位荷载闭式值一致");
    (void)imp;
    if (failures) return 1;
    std::cout << "ALL PASS — live six-component state influences\n";
    return 0;
}
