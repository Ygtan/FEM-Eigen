#include "fem_2d.hpp"
#include "live_state_influence_2d.hpp"

#include <algorithm>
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
bool close(double a, double b, double tol = 1e-9) {
    return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}
}

int main() {
    const double L = 10.0;
    Model2D m;
    m.nodes[1] = Eigen::Vector2d(0.0, 0.0);
    m.nodes[2] = Eigen::Vector2d(5.0, 0.0);
    m.nodes[3] = Eigen::Vector2d(10.0, 0.0);
    for (int eid = 1; eid <= 2; ++eid) {
        Model2D::Element e;
        e.id = eid;
        e.type = "BEAM";
        e.E = 3.0e10;
        e.A = 0.16;
        e.I = 0.02;
        e.Wt = 0.02 / 0.2;
        e.Wb = 0.02 / 0.2;
        e.h = 0.4;
        e.conn = {eid, eid + 1};
        m.elements.push_back(e);
    }
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({3, 2, 0.0});

    Model2D::LaneLoad lane;
    lane.id = 1;
    lane.nodes = {1, 2, 3};
    lane.q = -10500.0;
    lane.P = -270000.0;
    lane.dir = "GY";
    lane.method = "LINEAR";
    lane.impact = 1.25;
    m.laneLoads.push_back(lane);

    const LiveStateData2D data = compute2DLiveBeamStateInfluences(
        m, SolverType::SimplicialLDLT);
    check(data.lanes.size() == 1 && data.influences.size() == 4,
          "1 车道 × 2 梁单元 × 2 端全部输出完整状态影响线");
    check(data.lanes[0].factor == 1.25 && data.lanes[0].weights.size() == 3,
          "车道冲击系数与梯形积分权重取自同一口径");

    bool vectorsOk = true, finite = true;
    for (const auto& row : data.influences) {
        vectorsOk &= row.N.size() == 3 && row.My.size() == 3 && row.Vz.size() == 3;
        vectorsOk &= row.N.size() == row.My.size() && row.My.size() == row.Vz.size();
        for (std::size_t k = 0; k < row.N.size(); ++k)
            finite &= std::isfinite(row.N[k]) && std::isfinite(row.My[k])
                      && std::isfinite(row.Vz[k]);
    }
    check(vectorsOk && finite, "N/My/Vz 向量长度一致、有限且与车道位置数匹配");

    // 完整状态影响线与既有逐分量 computeInfluenceCurve 同值。
    bool sameCurve = true;
    for (const auto& row : data.influences) {
        for (const char* comp : {"N", "M", "V"}) {
            Model2D::InfluenceRequest req;
            req.id = row.elem * 10 + row.end;
            req.kind = "FORCE";
            req.elem = row.elem;
            req.end = row.end;
            req.component = comp;
            const InfluenceCurve c = computeInfluenceCurve(
                m, lane, req, SolverType::SimplicialLDLT);
            const std::vector<double>& got =
                comp[0] == 'N' ? row.N : (comp[0] == 'M' ? row.My : row.Vz);
            for (std::size_t k = 0; k < c.eta.size(); ++k)
                sameCurve &= close(got[k], c.eta[k]);
        }
    }
    check(sameCurve, "N/My/Vz 完整状态影响线与既有逐分量影响线同值");

    // 简支梁跨中单位力：反弯前跨端部剪力的闭式响应为 0.5，跨中弯矩为 L/4。
    const auto findRow = [&](int elem, int end) -> const LiveStateInfluence2D& {
        for (const auto& row : data.influences)
            if (row.elem == elem && row.end == end) return row;
        throw std::runtime_error("target not found");
    };
    const auto& e1j = findRow(1, 2);
    check(close(std::abs(e1j.My[1]), L / 4.0),
          "简支梁跨中单位集中力下跨中弯矩影响线 = L/4");
    check(close(std::abs(e1j.Vz[1]), 0.5),
          "简支梁跨中单位集中力下梁端剪力影响线 = 0.5");

    const std::string text = format2DLiveStateInfluenceText(data);
    check(text.find("basis=linear_elastic_2d_lane_model") != std::string::npos
          && text.find("lane_count=1") != std::string::npos
          && text.find("T 0 E1 i N=") != std::string::npos
          && text.find("\nend\n") != std::string::npos,
          "2D 完整状态文本模式/版本/目标行/结束标记完整");

    bool nonlinRejected = false;
    try {
        Model2D bad = m;
        bad.analysisType = "NONLINEAR";
        (void)compute2DLiveBeamStateInfluences(bad, SolverType::SimplicialLDLT);
    } catch (const std::exception&) {
        nonlinRejected = true;
    }
    bool nonlinLaneRejected = false;
    try {
        Model2D bad = m;
        bad.laneLoads[0].method = "NONLINEAR";
        (void)compute2DLiveBeamStateInfluences(bad, SolverType::SimplicialLDLT);
    } catch (const std::exception&) {
        nonlinLaneRejected = true;
    }
    check(nonlinRejected && nonlinLaneRejected,
          "几何非线性模型与 METHOD=NONLINEAR 车道显式拒绝完整线性状态");

    if (failures) return 1;
    std::cout << "ALL PASS — 2D live N/My/Vz state influences\n";
    return 0;
}
