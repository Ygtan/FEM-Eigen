// ============================================================
// nlstage_output_3d.hpp —— 非线性施工阶段 .nlstage.txt 写出（唯一真源）
//
// 本文件由 example_3d_stage_nl.cpp 的写出段原样抽出，供 exe 与
// fem_eigen_c.dll 的 fem_eigen_c_solve_3d_nonlinear 共用，确保两条
// 入口在相同输入下逐字节一致（包括默认流精度与 [NEWTON] 段格式）。
// 这里只格式化内核已经算出的 NLStageResult3D，不做任何力学计算。
// ============================================================
#pragma once

#include "fem_3d_nl.hpp"
#include "newton_output_3d.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

inline std::string writeNLStageResult(const std::string& outPath,
                                      const Model3D& m,
                                      const std::vector<NLStageResult3D>& stages,
                                      int prec = 0) {
    std::ofstream out(outPath);
    if (!out) throw std::runtime_error("无法写出 " + outPath);
    // 只在显式要求时改精度：默认路径的字节序列必须与历史版本逐字节相同。
    if (prec > 0) out << std::setprecision(prec);
    out << "# total equilibrium; do not sum stage displacements\n";
    out << "NSTAGES " << stages.size() << "\n";
    for (const auto& s : stages) {
        out << "STAGE " << s.id << " converged=" << (s.converged ? 1 : 0)
            << " ndof=" << s.u.size() << "\n";
        out << "[U]\n";
        for (std::size_t i = 0; i < s.dm.nodeIds.size(); ++i) {
            const int node = s.dm.nodeIds[i];
            const int n = std::min(s.dm.dofCount[i], 3);
            for (int k = 0; k < n; ++k) {
                const int d = s.dm.dofStart[i] + k;
                if (d < 0 || d >= static_cast<int>(s.u.size())) continue;
                out << node << " " << (k + 1) << " " << s.u[d] << "\n";
            }
        }
        out << "[CABLE]\n";
        for (const auto& [eid, T] : s.cableForce) {
            const auto it = s.cableL0.find(eid);
            const double L0 = (it == s.cableL0.end()) ? 0.0 : it->second;
            out << eid << " " << T << " " << L0 << "\n";
        }
        out << "[BEAM]\n";
        for (const auto& [eid, ends] : s.beamEnds) {
            const BeamEnd3D* pair[2] = {&ends.first, &ends.second};
            for (int end = 0; end < 2; ++end) {
                const BeamEnd3D& f = *pair[end];
                out << eid << " " << (end + 1)
                    << " " << f.N << " " << f.Vy << " " << f.Vz
                    << " " << f.T << " " << f.My << " " << f.Mz << "\n";
            }
        }
        if (!s.prestressStates.empty()) {
            out << "[PRESTRESSSTATE]\n";
            const std::streamsize oldPrec = out.precision();
            out << std::setprecision(12);
            for (const auto& ps : s.prestressStates) {
                out << "STAGE" << ps.stage
                    << " T" << ps.tensionStage << " P" << ps.id
                    << " SIGMA_CON=" << ps.sigmaCon
                    << " T0=" << ps.t0 << " T=" << ps.t
                    << " P=" << ps.P << " LOSS=" << ps.ratio
                    << " PE=" << ps.Pe << " SPE=" << ps.detail.sigmaPe
                    << " SL6=" << ps.detail.sigmaL6
                    << (ps.active ? "" : " ACTIVE=0") << "\n";
            }
            out.precision(oldPrec);
        }
        if (!s.newton.steps.empty())
            out << formatNewtonSection3D(s.newton, "[NEWTON]", s.id);
        else
            out << newtonErrorSection3D("[NEWTON]", "no_newton_solution");
        out << "[ENDSTAGE]\n";
    }
    // 没有索时，活载仍是参考几何上的线弹性影响线，与 example_3d_grillage 相同。
    // 有索时用末阶段切线刚度；冲击系数的基频也取这套切线，不用 EA/L。
    bool hasCable = false;
    for (const auto& e : m.elements)
        if (e.type == "CABLE") hasCable = true;
    auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
    auto endName = [](int end) { return end == 1 ? " i" : " j"; };
    if (!m.lanes.empty() && hasCable && !stages.empty() && stages.back().liveTangent) {
        const auto& back = stages.back();
        out << "live basis\nbasis=tangent\n";
        if (back.liveImpact.automatic) {
            out << "lane impact\n";
            out << "f1_vertical=" << back.liveImpact.f1
                << " impact_mu=" << back.liveImpact.mu
                << " impact_factor=" << back.liveImpact.factor << "\n";
        }
        out << "live beam envelope\n";
        for (const auto& e : back.liveBeam)
            out << "E" << e.elem << endName(e.end)
                << " MyMin=" << nz(e.MyMin) << " MyMax=" << nz(e.MyMax)
                << " VzMin=" << nz(e.VzMin) << " VzMax=" << nz(e.VzMax) << "\n";
        if (!back.liveDisp.empty()) {
            out << "stage live envelope\n";
            for (const auto& e : back.liveDisp)
                out << "STAGE" << e.stage << " max=" << e.maxVal
                    << " min=" << e.minVal << "\n";
        }
    }
    if (!m.lanes.empty() && !hasCable) {
        LaneImpact3D imp;
        auto liveBeam = compute3DLiveBeamEnvelope(m, &imp);
        if (imp.automatic) {
            out << "lane impact\n";
            out << "f1_vertical=" << imp.f1
                << " impact_mu=" << imp.mu
                << " impact_factor=" << imp.factor << "\n";
        }
        out << "live beam envelope\n";
        for (auto& e : liveBeam)
            out << "E" << e.elem << endName(e.end)
                << " MyMin=" << nz(e.MyMin) << " MyMax=" << nz(e.MyMax)
                << " VzMin=" << nz(e.VzMin) << " VzMax=" << nz(e.VzMax) << "\n";
        if (!m.influences.empty()) {
            auto live = compute3DStageLiveEnvelope(m, m.influences.front());
            out << "stage live envelope\n";
            for (const auto& e : live)
                out << "STAGE" << e.stage << " max=" << e.maxVal
                    << " min=" << e.minVal << "\n";
        }
    }
    if (!out) throw std::runtime_error("写出失败: " + outPath);
    return outPath;
}

}  // namespace fem
