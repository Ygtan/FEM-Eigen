// 非线性施工阶段的文件接口。
// 读入与线性阶段相同的 .dat，调用 solveModel3DStagesNonlinear。
// 每个阶段的位移是当前结构的全量平衡，不能按线性增量累加。
//
// 用法::
//   example_3d_stage_nl <model.dat>                     # 默认口径（与既有归档逐字节一致）
//   example_3d_stage_nl <model.dat> --prec=17           # 结果文件用 17 位有效数字
//   example_3d_stage_nl <model.dat> --tol-tension=1e-8  # 收紧 TENSION= 外层调索容差
//
// 两个开关都**默认关闭**：不带参数时的输出与历史版本逐字节相同，45 个归档的
// 严格哈希基线不受影响。开 `--prec` 是为了让反演/灵敏度迭代能读到 1e-9 m 级
// 位移（默认流精度只有 6 位有效数字，1e-2 m 量级的位移只能读到 1e-7 m）。
#include "fem_3d_nl.hpp"
#include "newton_output_3d.hpp"   // [NEWTON]：每阶段内层共转列式 Newton 过程

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace fem;

int main(int argc, char** argv) {
    setupConsoleUTF8();
    std::string path;
    int prec = 0;                 // 0 = 不设置，保持内核默认流精度
    double tolTension = -1.0;     // <0 = 不覆盖，保持 NonlinearOptions3D 默认
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a.rfind("--prec=", 0) == 0) {
            prec = std::atoi(a.c_str() + 7);
            if (prec < 0 || prec > 17) {
                std::cerr << "--prec 取值 0..17\n";
                return 2;
            }
        } else if (a.rfind("--tol-tension=", 0) == 0) {
            tolTension = std::atof(a.c_str() + 14);
            if (!(tolTension > 0.0)) {
                std::cerr << "--tol-tension 必须为正\n";
                return 2;
            }
        } else if (a.rfind("--", 0) == 0) {
            std::cerr << "未知选项 " << a << "\n";
            return 2;
        } else if (path.empty()) {
            path = a;
        } else {
            std::cerr << "多余参数 " << a << "\n";
            return 2;
        }
    }
    if (path.empty()) {
        std::cerr << "用法: example_3d_stage_nl <model.dat>"
                     " [--prec=N] [--tol-tension=X]\n";
        return 2;
    }
    try {
        Model3D m = readModel3D(path);
        NonlinearOptions3D nl;
        nl.loadSteps = 4;
        nl.maxIter = 25;
        if (tolTension > 0.0) nl.tolTensionStage = tolTension;
        const auto stages = solveModel3DStagesNonlinear(m, nl);

        const std::string outPath = path + ".nlstage.txt";
        std::ofstream out(outPath);
        if (!out) throw std::runtime_error("无法写出 " + outPath);
        // 只在显式要求时改精度：默认路径的字节序列必须与历史版本一致。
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
            // STAGEEVOL=1（opt-in）：本阶段已张拉演化束的当前状态；默认空，
            // 既有 _nlstage.txt 逐字节不变。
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
            // 内层 Newton 过程：每阶段一段。与 [LENGTH] 的外层迭代不是一层；
            // 本算例的 TENSION= 调索另由 CableLengthResult3D 处理，不在结果
            // 文件里重复堆中间求解。阶段位移是全量平衡，不能跨阶段累加。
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
        if (!m.lanes.empty() && hasCable && !stages.empty() && stages.back().liveTangent) {
            auto endName = [](int end) { return end == 1 ? " i" : " j"; };
            auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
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
            auto endName = [](int end) { return end == 1 ? " i" : " j"; };
            auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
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
                for (auto& e : live)
                    out << "STAGE" << e.stage << " max=" << e.maxVal
                        << " min=" << e.minVal << "\n";
            }
        }
        std::cout << "wrote " << outPath << " stages=" << stages.size() << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
