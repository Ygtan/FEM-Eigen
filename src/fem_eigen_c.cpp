// FEM-Eigen 稳定 C ABI 实现（B-5）。
// 进程内直接调用 fem_3d.hpp 内核；C++ 异常一律在边界内捕获，
// 绝不越过 extern "C" 接口。诊断 JSON 由本库 malloc 分配。
#include "fem_eigen_c.h"

#include "fem_2d.hpp"
#include "stage_output_2d.hpp"
#include "fatigue_output_2d.hpp"
#include "fem_3d.hpp"
#include "fem_3d_nl.hpp"
#include "nlstage_output_3d.hpp"
#include "psc_secondary_output_3d.hpp"
#include "psc_section_stiffness_output_3d.hpp"
#include "psc_bond_slip_output_3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

thread_local std::string g_last_error;

void set_error(const std::string& msg) { g_last_error = msg; }

char* dup_c_string(const std::string& s) {
    char* p = static_cast<char*>(std::malloc(s.size() + 1));
    if (!p) return nullptr;
    std::memcpy(p, s.c_str(), s.size() + 1);
    return p;
}

std::string json_escape(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        switch (c) {
            case '\\': out += "\\\\"; break;
            case '"': out += "\\\""; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out += static_cast<char>(c);
                }
        }
    }
    return out;
}

std::string json_num(double v) {
    if (!std::isfinite(v)) return "null";
    std::ostringstream os;
    os << std::setprecision(17) << v;
    return os.str();
}

std::string json_bool(bool v) { return v ? "true" : "false"; }

std::string make_diag_json(const fem::SolveDiagnostics3D& sd,
                           double elapsed_ms, int stages,
                           std::size_t nodes, std::size_t elements,
                           const std::string& summary_path) {
    std::ostringstream os;
    os << "{\"abi_version\":" << FEM_EIGEN_C_ABI_VERSION
       << ",\"version\":\"" << FEM_EIGEN_C_VERSION_STRING << "\""
       << ",\"backend\":\"" << json_escape(sd.backend) << "\""
       << ",\"fell_back\":" << json_bool(sd.fellBack)
       << ",\"fallback_reason\":\"" << json_escape(sd.fallbackReason) << "\""
       << ",\"relative_residual\":" << json_num(sd.relativeResidual)
       << ",\"solves\":" << sd.solves
       << ",\"dofs\":" << sd.dofs
       << ",\"elapsed_ms\":" << json_num(elapsed_ms)
       << ",\"stages\":" << stages
       << ",\"nodes\":" << nodes
       << ",\"elements\":" << elements
       << ",\"summary_path\":\"" << json_escape(summary_path) << "\"}";
    return os.str();
}

std::string make_nl_diag_json(const std::vector<fem::NLStageResult3D>& stages,
                              const fem::NonlinearOptions3D& opt,
                              double elapsed_ms, int failed_stages,
                              std::size_t nodes, std::size_t elements,
                              const std::string& result_path) {
    int total_iter = 0;
    double residual_worst = 0.0;
    for (const auto& s : stages) {
        total_iter += s.newton.totalIterations;
        if (s.newton.steps.empty()) {
            residual_worst = std::numeric_limits<double>::infinity();
        } else {
            residual_worst = std::max(residual_worst, s.newton.residualLast);
        }
    }
    const double res_first = stages.empty() ? 0.0 : stages.front().newton.residualFirst;
    const double res_last = stages.empty() ? 0.0 : stages.back().newton.residualLast;
    std::ostringstream os;
    os << "{\"abi_version\":" << FEM_EIGEN_C_ABI_VERSION
       << ",\"version\":\"" << FEM_EIGEN_C_VERSION_STRING << "\""
       << ",\"kind\":\"nonlinear_stages\""
       << ",\"converged\":" << json_bool(failed_stages == 0)
       << ",\"stages\":" << stages.size()
       << ",\"failed_stages\":" << failed_stages
       << ",\"load_steps\":" << opt.loadSteps
       << ",\"max_iter\":" << opt.maxIter
       << ",\"tol_force\":" << json_num(opt.tolForce)
       << ",\"tol_disp\":" << json_num(opt.tolDisp)
       << ",\"total_iterations\":" << total_iter
       << ",\"residual_first\":" << json_num(res_first)
       << ",\"residual_last\":" << json_num(res_last)
       << ",\"residual_worst\":" << json_num(residual_worst)
       << ",\"elapsed_ms\":" << json_num(elapsed_ms)
       << ",\"nodes\":" << nodes
       << ",\"elements\":" << elements
       << ",\"result_path\":\"" << json_escape(result_path) << "\"}";
    return os.str();
}

void write_summary(const std::string& summary_path,
                   const fem::Model3D& m,
                   const std::vector<fem::StageResult3D>& stages,
                   const std::vector<fem::DisplacementEnvelope3D>& dispEnv,
                   const std::vector<fem::BeamEnvelope3D>& beamEnv,
                   const fem::SolveDiagnostics3D& sd,
                   double elapsed_ms) {
    std::ofstream out(summary_path);
    if (!out) throw std::runtime_error("无法写出三维结果摘要: " + summary_path);
    {
        const std::streamsize oldPrec = out.precision();
        const std::ios::fmtflags oldFlags = out.flags();
        out << "solver info\n"
            << "backend=" << sd.backend
            << " fallback=" << (sd.fellBack ? 1 : 0)
            << " residual=" << std::setprecision(6) << sd.relativeResidual
            << " solves=" << sd.solves
            << " dofs=" << sd.dofs
            << " elapsed_ms=" << std::fixed << std::setprecision(1) << elapsed_ms << "\n";
        out.flags(oldFlags);
        out.precision(oldPrec);
        if (sd.fellBack)
            out << "fallback_reason=" << sd.fallbackReason << "\n";
        if (sd.tensionOnly != "off")
            out << "tension_only=" << sd.tensionOnly
                << " rounds=" << sd.tensionOnlyRounds
                << " deactivated=" << (sd.tensionOnlyDeactivated.empty()
                                       ? std::string("-") : sd.tensionOnlyDeactivated)
                << " min_active_n=" << std::setprecision(6) << sd.tensionOnlyMinActiveN
                << "\n";
    }
    out << "stage displacement envelope\n";
    for (const auto& e : dispEnv)
        out << "N" << e.node << " dof" << e.dof
            << " min=" << e.minVal << " max=" << e.maxVal << "\n";
    out << "beam force envelope\n";
    for (const auto& e : beamEnv) {
        out << "E" << e.id
            << " Nmin=" << e.Nmin << " Nmax=" << e.Nmax
            << " VyMin=" << e.VyMin << " VyMax=" << e.VyMax
            << " VzMin=" << e.VzMin << " VzMax=" << e.VzMax
            << " Tmin=" << e.Tmin << " Tmax=" << e.Tmax
            << " MyMin=" << e.MyMin << " MyMax=" << e.MyMax
            << " MzMin=" << e.MzMin << " MzMax=" << e.MzMax
            << (e.valid ? "" : " invalid=1") << "\n";
    }
    auto nz = [](double v) { return v == 0.0 ? 0.0 : v; };
    auto endName = [](int end) { return end == 1 ? " i" : " j"; };
    auto finalBeam = fem::compute3DFinalStageBeamForces(m, stages);
    out << "final stage beam force\n";
    for (const auto& e : finalBeam)
        out << "E" << e.elem << endName(e.end)
            << " N=" << nz(e.N) << " Vy=" << nz(e.Vy) << " Vz=" << nz(e.Vz)
            << " T=" << nz(e.T) << " My=" << nz(e.My) << " Mz=" << nz(e.Mz) << "\n";
    auto finalDisp = fem::compute3DFinalStageDisplacement(m, stages);
    out << "final stage displacement\n";
    for (const auto& e : finalDisp)
        out << "N" << e.node << " dof" << e.dof << " u=" << nz(e.minVal) << "\n";
    fem::write_stage_prestress_secondary(out, stages);
    fem::write_stage_section_stiffness(out, stages);
    fem::write_stage_bond_slip(out, stages);
    if (!out) throw std::runtime_error("写出三维结果摘要失败: " + summary_path);
}

}  // namespace

extern "C" {

FEM_EIGEN_C_API int fem_eigen_c_abi_version(void) {
    return FEM_EIGEN_C_ABI_VERSION;
}

FEM_EIGEN_C_API const char* fem_eigen_c_version_string(void) {
    return FEM_EIGEN_C_VERSION_STRING;
}

FEM_EIGEN_C_API const char* fem_eigen_c_last_error(void) {
    return g_last_error.c_str();
}

FEM_EIGEN_C_API int fem_eigen_c_solve_3d(const char* dat_path,
                                         const char* summary_path,
                                         char** out_diag_json) {
    g_last_error.clear();
    if (out_diag_json) *out_diag_json = nullptr;
    if (!dat_path || !*dat_path || !summary_path || !*summary_path) {
        set_error("fem_eigen_c_solve_3d: dat_path / summary_path 不能为空");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    try {
        const std::string dat(dat_path);
        const std::string summary(summary_path);
        {
            std::ifstream probe(dat);
            if (!probe) {
                set_error("输入 .dat 不存在或不可读: " + dat);
                return FEM_EIGEN_C_ERR_INPUT;
            }
        }
        fem::Model3D m = fem::readModel3D(dat);
        fem::lastSolveDiagnostics3D() = fem::SolveDiagnostics3D{};
        const auto t0 = std::chrono::steady_clock::now();
        auto stages = fem::solveModel3DStages(
            m, 6, 1e-4, fem::SolverType::SimplicialLDLT);
        auto dispEnv = fem::compute3DDisplacementEnvelope(m, stages);
        auto beamEnv = fem::compute3DBeamEnvelope(m, stages);
        const double elapsed_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
        const auto& sd = fem::lastSolveDiagnostics3D();
        try {
            write_summary(summary, m, stages, dispEnv, beamEnv, sd, elapsed_ms);
        } catch (const std::exception& e) {
            set_error(e.what());
            return FEM_EIGEN_C_ERR_OUTPUT;
        }
        if (out_diag_json) {
            const std::string js = make_diag_json(
                sd, elapsed_ms, static_cast<int>(stages.size()),
                m.nodes.size(), m.elements.size(), summary);
            *out_diag_json = dup_c_string(js);
            if (!*out_diag_json) {
                set_error("诊断 JSON 内存分配失败");
                return FEM_EIGEN_C_ERR_OUTPUT;
            }
        }
        return FEM_EIGEN_C_OK;
    } catch (const std::exception& e) {
        set_error(std::string("3D 求解异常: ") + e.what());
        return FEM_EIGEN_C_ERR_EXCEPTION;
    } catch (...) {
        set_error("3D 求解发生未知异常（已阻断在 C ABI 边界内）");
        return FEM_EIGEN_C_ERR_EXCEPTION;
    }
}

FEM_EIGEN_C_API int fem_eigen_c_solve_3d_nonlinear(const char* dat_path,
                                                   const char* result_path,
                                                   char** out_diag_json) {
    g_last_error.clear();
    if (out_diag_json) *out_diag_json = nullptr;
    if (!dat_path || !*dat_path) {
        set_error("fem_eigen_c_solve_3d_nonlinear: dat_path 不能为空");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    if (result_path && !*result_path) {
        set_error("fem_eigen_c_solve_3d_nonlinear: result_path 不能为空串");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    try {
        const std::string dat(dat_path);
        const std::string out = (result_path && *result_path)
                                    ? std::string(result_path)
                                    : (dat + ".nlstage.txt");
        {
            std::ifstream probe(dat);
            if (!probe) {
                set_error("输入 .dat 不存在或不可读: " + dat);
                return FEM_EIGEN_C_ERR_INPUT;
            }
        }
        fem::Model3D m = fem::readModel3D(dat);
        fem::NonlinearOptions3D nl;
        nl.loadSteps = 4;
        nl.maxIter = 25;
        const auto t0 = std::chrono::steady_clock::now();
        auto stages = fem::solveModel3DStagesNonlinear(m, nl);
        const double elapsed_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
        int failed_stages = 0;
        for (const auto& s : stages)
            if (!s.converged || !s.newton.converged) ++failed_stages;
        try {
            fem::writeNLStageResult(out, m, stages, 0);
        } catch (const std::exception& e) {
            set_error(e.what());
            return FEM_EIGEN_C_ERR_OUTPUT;
        }
        if (out_diag_json) {
            const std::string js = make_nl_diag_json(
                stages, nl, elapsed_ms, failed_stages,
                m.nodes.size(), m.elements.size(), out);
            *out_diag_json = dup_c_string(js);
            if (!*out_diag_json) {
                set_error("非线性诊断 JSON 内存分配失败");
                return FEM_EIGEN_C_ERR_OUTPUT;
            }
        }
        if (failed_stages > 0) {
            set_error("3D 非线性阶段存在未收敛阶段: " +
                      std::to_string(failed_stages) + "/" +
                      std::to_string(stages.size()));
            return FEM_EIGEN_C_ERR_SOLVE;
        }
        return FEM_EIGEN_C_OK;
    } catch (const std::exception& e) {
        set_error(std::string("3D 非线性求解异常: ") + e.what());
        return FEM_EIGEN_C_ERR_EXCEPTION;
    } catch (...) {
        set_error("3D 非线性求解发生未知异常（已阻断在 C ABI 边界内）");
        return FEM_EIGEN_C_ERR_EXCEPTION;
    }
}

FEM_EIGEN_C_API int fem_eigen_c_solve_2d(const char* dat_path,
                                         const char* result_path,
                                         char** out_diag_json) {
    g_last_error.clear();
    if (out_diag_json) *out_diag_json = nullptr;
    if (!dat_path || !*dat_path) {
        set_error("fem_eigen_c_solve_2d: dat_path 不能为空");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    if (result_path && !*result_path) {
        set_error("fem_eigen_c_solve_2d: result_path 不能为空串");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    try {
        const std::string dat(dat_path);
        const std::string out = (result_path && *result_path)
                                    ? std::string(result_path)
                                    : (dat + ".result");
        {
            std::ifstream probe(dat);
            if (!probe) {
                set_error("输入 .dat 不存在或不可读: " + dat);
                return FEM_EIGEN_C_ERR_INPUT;
            }
        }
        fem::Model2D m = fem::readModel2D(dat);
        const auto t0 = std::chrono::steady_clock::now();
        const fem::ModelResult r = fem::solveModel2D(
            m, fem::SolverType::SimplicialLDLT);
        const std::vector<fem::ElementForce> forces = fem::elementForces2D(m, r.U);
        double max_abs_disp = 0.0;
        for (int i = 0; i < r.U.size(); ++i)
            max_abs_disp = std::max(max_abs_disp, std::abs(r.U(i)));
        const double elapsed_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
        try {
            fem::writeResult(out, m, r, forces);
        } catch (const std::exception& e) {
            set_error(e.what());
            return FEM_EIGEN_C_ERR_OUTPUT;
        }
        if (out_diag_json) {
            std::ostringstream os;
            os << "{\"abi_version\":" << FEM_EIGEN_C_ABI_VERSION
               << ",\"version\":\"" << FEM_EIGEN_C_VERSION_STRING << "\""
               << ",\"kind\":\"2d_linear\""
               << ",\"solver\":\"SimplicialLDLT\""
               << ",\"nodes\":" << m.nodes.size()
               << ",\"elements\":" << m.elements.size()
               << ",\"dofs\":" << r.U.size()
               << ",\"max_abs_disp\":" << json_num(max_abs_disp)
               << ",\"elapsed_ms\":" << json_num(elapsed_ms)
               << ",\"result_path\":\"" << json_escape(out) << "\"}";
            *out_diag_json = dup_c_string(os.str());
            if (!*out_diag_json) {
                set_error("诊断 JSON 内存分配失败");
                return FEM_EIGEN_C_ERR_OUTPUT;
            }
        }
        return FEM_EIGEN_C_OK;
    } catch (const std::exception& e) {
        set_error(std::string("2D 求解异常: ") + e.what());
        return FEM_EIGEN_C_ERR_EXCEPTION;
    } catch (...) {
        set_error("2D 求解发生未知异常（已阻断在 C ABI 边界内）");
        return FEM_EIGEN_C_ERR_EXCEPTION;
    }
}

FEM_EIGEN_C_API int fem_eigen_c_solve_2d_stage(const char* dat_path,
                                               const char* stages_path,
                                               const char* fatigue_path,
                                               char** out_diag_json) {
    g_last_error.clear();
    if (out_diag_json) *out_diag_json = nullptr;
    if (!dat_path || !*dat_path) {
        set_error("fem_eigen_c_solve_2d_stage: dat_path 不能为空");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    if (stages_path && !*stages_path) {
        set_error("fem_eigen_c_solve_2d_stage: stages_path 不能为空串");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    if (fatigue_path && !*fatigue_path) {
        set_error("fem_eigen_c_solve_2d_stage: fatigue_path 不能为空串");
        return FEM_EIGEN_C_ERR_ARGUMENT;
    }
    try {
        const std::string dat(dat_path);
        {
            std::ifstream probe(dat);
            if (!probe) {
                set_error("输入 .dat 不存在或不可读: " + dat);
                return FEM_EIGEN_C_ERR_INPUT;
            }
        }
        auto stemOf = [](const std::string& p) {
            const std::size_t q = p.rfind(".dat");
            if (q != std::string::npos && q + 4 == p.size()) return p.substr(0, q);
            return p;
        };
        const std::string stem = stemOf(dat);
        const std::string stagesOut = (stages_path && *stages_path)
                                          ? std::string(stages_path)
                                          : (stem + "_stages.txt");
        const auto t0 = std::chrono::steady_clock::now();
        fem::Model2D m = fem::readModel2D(dat);
        const std::vector<fem::StageResult> stages =
            fem::solveModel2DStages(m, fem::SolverType::SimplicialLDLT);
        int fatigueStages = 0;
        std::size_t fatigueRows = 0;
        double maxDamage = 0.0;
        for (const auto& sr : stages) {
            if (!sr.fatigue.empty()) ++fatigueStages;
            for (const auto& r : sr.fatigue) {
                ++fatigueRows;
                maxDamage = std::max(maxDamage, r.damageTotal);
            }
        }
        try {
            std::ofstream out(stagesOut);
            if (!out) throw std::runtime_error("无法写入施工阶段结果: " + stagesOut);
            out << fem::formatStageResults2D(m, stages);
        } catch (const std::exception& e) {
            set_error(e.what());
            return FEM_EIGEN_C_ERR_OUTPUT;
        }
        std::string fatigueOut;
        if (fatigue_path && *fatigue_path) {
            fatigueOut = std::string(fatigue_path);
        } else if (fatigueRows > 0 || fatigueStages > 0) {
            fatigueOut = stem + ".stage.fatigue.txt";
        }
        if (!fatigueOut.empty()) {
            try {
                std::ofstream fout(fatigueOut);
                if (!fout)
                    throw std::runtime_error("无法写入阶段疲劳退化明细: " + fatigueOut);
                fout << fem::formatStageFatigueSection2D(stages);
            } catch (const std::exception& e) {
                set_error(e.what());
                return FEM_EIGEN_C_ERR_OUTPUT;
            }
        }
        const double elapsed_ms =
            std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - t0).count();
        if (out_diag_json) {
            std::ostringstream os;
            os << "{\"abi_version\":" << FEM_EIGEN_C_ABI_VERSION
               << ",\"version\":\"" << FEM_EIGEN_C_VERSION_STRING << "\""
               << ",\"kind\":\"2d_stage\""
               << ",\"solver\":\"SimplicialLDLT\""
               << ",\"stages\":" << stages.size()
               << ",\"nodes\":" << m.nodes.size()
               << ",\"elements\":" << m.elements.size()
               << ",\"fatigue_stages\":" << fatigueStages
               << ",\"fatigue_rows\":" << fatigueRows
               << ",\"fatigue_max_damage\":" << json_num(maxDamage)
               << ",\"elapsed_ms\":" << json_num(elapsed_ms)
               << ",\"stages_path\":\"" << json_escape(stagesOut) << "\""
               << ",\"fatigue_path\":"
               << (fatigueOut.empty() ? std::string("null")
                                      : ("\"" + json_escape(fatigueOut) + "\""))
               << "}";
            *out_diag_json = dup_c_string(os.str());
            if (!*out_diag_json) {
                set_error("诊断 JSON 内存分配失败");
                return FEM_EIGEN_C_ERR_OUTPUT;
            }
        }
        return FEM_EIGEN_C_OK;
    } catch (const std::exception& e) {
        set_error(std::string("2D 阶段求解异常: ") + e.what());
        return FEM_EIGEN_C_ERR_EXCEPTION;
    } catch (...) {
        set_error("2D 阶段求解发生未知异常（已阻断在 C ABI 边界内）");
        return FEM_EIGEN_C_ERR_EXCEPTION;
    }
}

FEM_EIGEN_C_API void fem_eigen_c_free_string(char* s) {
    std::free(s);
}

}  // extern "C"
