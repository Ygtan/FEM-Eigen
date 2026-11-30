// inerter_td_probe.cpp — 惯容两种模拟方式的位移时程探针（文件驱动 CLI）
//
// 读通用 FEM-Eigen *.dat（readModel3D）→ Newmark-β 完整正弦荷载 → 输出
// 指定节点/自由度的位移时程 CSV。专为"AOD 质量放大 vs 原生惯容端口"
// 的时程对拍设计；不改任何既有求解器 / 探针，默认零污染。
//
// 输入 *.cfg（纯 ASCII，键=值，#/! 注释，空格分隔）：
//   MODEL=<path.dat>    OUT=<path.csv>
//   DT=<s>  TEND=<s>  CYCLES=<n>     CNODE=<id>  CDOF=<1..6>
//   MASSMODE=<0|1>  BETA=<b>  GAMMA=<g>  TOL=<r>  MAXITER=<n>
//   FAMP=<N>   （可选：把 *.dat 里的 *CLOAD 作为单位幅值，整体缩放到此值；
//                缺省 1.0 = 直接用 .dat 的 *CLOAD 数值）
//   SNODE=<id> SDOF=<1..6> SM2=<kg> ALPHA=<a>
//               （可选：*.dat 含 *CE 时启用 CE 精确缩聚，并额外输出 T2 行：
//                辅助节点 u2/v2/a2 与真实质量受力 F2=m2*a2）
//   VARRATIO=1 VR_CE=<i> VR_TERM=<j> VR_MASTER=<node:dof> VR_BASE=<b>
//   VR_DLO=<d1> VR_DHI=<d2> VR_RLO=<r1> VR_RHI=<r2> FREQ=<Hz>
//   HHT_ALPHA=<a>
//               （可选：变速比 CE，每步按上一步主位移刷新 CE 系数；
//                ratio=rLo(|u|<=dLo) / 线性(dLo~dHi) / rHi(|u|>=dHi)，
//                系数=base*ratio；FREQ>0 时荷载取 Fref*sin(2π*FREQ*t)，
//                额外输出 T3,<step>,<t>,<ratio> 行。
//                VARRATIO=1 走全自由度 Lagrange+HHT-α 求解器对齐 ANSYS；
//                HHT_ALPHA=-0.005 为 ANSYS TRANS 默认数值耗散）
//
// 力学：Fref 来自 *.dat 的 *CLOAD（与 solveModel3D 同口径）；
//   Fext(t)=FAMP*Fref*sin(2π·CYCLES·t/TEND)。
//   一致质量矩阵（默认）才能装配 INERTER 的非对角质量。
//
// 输出 CSV（无表头，逗号分隔）：
//   T,<step>,<t>,<lambda>,<u>,<v>,<a>,<residual>,<iter>
//   S,<key>,<value>   （控制量诊断：m_total/f_closed/umax 等）
#include "dynamic_newmark_3d.hpp"
#include "dynamic_newmark_ce_3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <string>

namespace {

std::vector<std::string> split(const std::string& s) {
    std::istringstream is(s);
    std::vector<std::string> t;
    std::string x;
    while (is >> x) t.push_back(x);
    return t;
}

std::map<std::string, std::string> readKV(const std::string& path) {
    std::map<std::string, std::string> kv;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open cfg: " + path);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        auto t = split(line);
        if (t.empty() || t[0][0] == '#' || t[0][0] == '!') continue;
        for (const auto& tok : t) {
            const auto p = tok.find('=');
            if (p == std::string::npos) continue;
            kv[tok.substr(0, p)] = tok.substr(p + 1);
        }
    }
    return kv;
}

double getD(const std::map<std::string, std::string>& kv,
            const std::string& k, double d) {
    auto it = kv.find(k);
    if (it == kv.end()) return d;
    try { return std::stod(it->second); }
    catch (const std::exception&) { return d; }
}
int getI(const std::map<std::string, std::string>& kv,
         const std::string& k, int d) {
    return static_cast<int>(getD(kv, k, static_cast<double>(d)));
}
std::string getS(const std::map<std::string, std::string>& kv,
                 const std::string& k, const std::string& d) {
    auto it = kv.find(k);
    return it == kv.end() ? d : it->second;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: inerter_td_probe <input.cfg> <output.csv>\n");
        return 2;
    }
    try {
        const auto kv = readKV(argv[1]);
        const std::string model = getS(kv, "MODEL", "");
        if (model.empty()) throw std::runtime_error("MODEL not set");
        fem::Model3D m = fem::readModel3D(model);

        // FAMP：把 *CLOAD 参考力按幅值缩放（Fref 本身来自 .dat）。
        const double famp = getD(kv, "FAMP", 1.0);
        if (famp != 1.0) {
            for (auto& ld : m.loads) std::get<2>(ld) *= famp;
        }

        fem::NewmarkOptions3D opt;
        opt.dt = getD(kv, "DT", 0.001);
        opt.tEnd = getD(kv, "TEND", 1.0);
        opt.beta = getD(kv, "BETA", 0.25);
        opt.gamma = getD(kv, "GAMMA", 0.5);
        opt.massMode = getI(kv, "MASSMODE", 0);
        opt.tolForce = getD(kv, "TOL", 1.0e-9);
        opt.maxIter = getI(kv, "MAXITER", 40);
        opt.loadType = 3;
        opt.sineCycles = getI(kv, "CYCLES", 1);
        opt.ctrlNode = getI(kv, "CNODE", 1);
        opt.ctrlDof = getI(kv, "CDOF", 1);

        // 含 *CE 时自动走精确缩聚动力路径；无 CE 时走原求解器（逐位不变）。
        const bool hasCe = !m.ces.empty();
        const int nRatio = getI(kv, "VARRATIO", 0);
        const bool varRatio = nRatio > 0;
        std::vector<fem::CeState3D> trace;
        std::vector<double> ratioTrace;
        std::vector<fem::CeRatioRule> rules;
        fem::NewmarkResult3D r;
        if (varRatio) {
            rules.reserve(static_cast<std::size_t>(nRatio));
            // 单规则且存在无编号旧键 → 走旧语法（向后兼容，逐位一致）；
            // 否则按编号键 VR_*_<i>（i 从 1 起）读取。
            const bool legacy = (nRatio == 1 && kv.count("VR_CE") != 0 &&
                                 kv.count("VR_CE_1") == 0);
            for (int i = 1; i <= nRatio; ++i) {
                const std::string sfx = legacy ? "" : "_" + std::to_string(i);
                fem::CeRatioRule rule;
                rule.ceIndex = getI(kv, "VR_CE" + sfx, 0);
                rule.termIndex = getI(kv, "VR_TERM" + sfx, 0);
                // VR_MASTER=<node:dof>
                const std::string vm = getS(kv, "VR_MASTER" + sfx, "1:1");
                const auto colon = vm.find(':');
                if (colon != std::string::npos) {
                    rule.masterNode = std::stoi(vm.substr(0, colon));
                    rule.masterDof = std::stoi(vm.substr(colon + 1));
                }
                rule.base = getD(kv, "VR_BASE" + sfx, 1.0);
                // 三折线（平台 rLo → 线性 → 平台 rHi）折叠为两点折线表；
                // 两侧平台由 ratioAt 的 <=front / >=back 分支表达，段间线性插值。
                rule.points.push_back(
                    {getD(kv, "VR_DLO" + sfx, 0.0), getD(kv, "VR_RLO" + sfx, 1.0)});
                rule.points.push_back(
                    {getD(kv, "VR_DHI" + sfx, 1.0), getD(kv, "VR_RHI" + sfx, 1.0)});
                rules.push_back(rule);
            }
            const double freq = getD(kv, "FREQ", 0.0);
            const double hhtAlpha = getD(kv, "HHT_ALPHA", 0.0);
            r = fem::solveNewmarkDynamic3D_CeVariableLagrange(m, opt, rules,
                    &trace, &ratioTrace, freq, hhtAlpha);
        } else if (hasCe) r = fem::solveNewmarkDynamic3D_CE(m, opt, &trace);
        else              r = fem::solveNewmarkDynamic3D(m, opt);

        std::ofstream out(argv[2]);
        out << std::setprecision(14);
        auto S = [&](const char* k, double v) {
            out << "S," << k << "," << v << "\n";
        };
        S("converged", r.converged ? 1.0 : 0.0);
        S("steps", static_cast<double>(r.steps));
        S("error_empty", r.error.empty() ? 1.0 : 0.0);
        if (!r.error.empty()) out << "S,error_msg," << r.error << "\n";
        S("mass_total", r.massTotal);
        S("dt", opt.dt); S("tend", opt.tEnd);
        S("cycles", static_cast<double>(opt.sineCycles));
        S("cnode", static_cast<double>(opt.ctrlNode));
        S("cdof", static_cast<double>(opt.ctrlDof));
        S("famp", famp);

        double umax = 0.0;
        for (const auto& p : r.points) {
            out << "T," << p.step << "," << p.t << "," << p.lambda << ","
                << p.ctrlDisp << "," << p.ctrlVel << "," << p.ctrlAcc << ","
                << p.residual << "," << p.iterations << "\n";
            umax = std::max(umax, std::abs(p.ctrlDisp));
        }

        // CE 机构内部状态：辅助节点行程 u2、真实质量受力 F2=m2*a2。
        // 以独立 T2 行输出，非 CE 模型的 CSV 逐字不变。
        S("ce_mode", hasCe ? 1.0 : 0.0);
        if (varRatio) {
            S("var_ratio", 1.0);
            S("n_rules", static_cast<double>(rules.size()));
            S("n_ratios", static_cast<double>(ratioTrace.size()));
            const std::size_t nr = rules.size();
            if (nr == 1) {
                // 单规则：旧格式 T3,<i>,<t>,<ratio>（逐位不变）
                for (std::size_t i = 0; i < ratioTrace.size() && i < r.points.size(); ++i) {
                    out << "T3," << i << "," << r.points[i].t << ","
                        << ratioTrace[i] << "\n";
                }
            } else {
                // 多规则：ratioTrace 每步交错 nr 个 → T3,<step>,<t>,<ruleIdx>,<ratio>
                for (std::size_t i = 0; i < ratioTrace.size(); ++i) {
                    const std::size_t step = i / nr;
                    const std::size_t ruleIdx = i % nr;
                    const double t = (step < r.points.size())
                                   ? r.points[step].t : 0.0;
                    out << "T3," << step << "," << t << "," << ruleIdx << ","
                        << ratioTrace[i] << "\n";
                }
            }
        }
        if (hasCe) {
            const auto dm = fem::buildDofMap3D(m);
            const int sd = dm.safeDof(getI(kv, "SNODE", 2), getI(kv, "SDOF", 2) - 1);
            const double m2 = getD(kv, "SM2", 0.0);
            const double alpha = getD(kv, "ALPHA", 0.0);
            S("slave_dof", static_cast<double>(sd));
            S("m2", m2);
            S("alpha", alpha);
            S("b_equiv", alpha * alpha * m2);
            S("n_states", static_cast<double>(trace.size()));
            for (std::size_t i = 0; i < r.points.size() && i < trace.size(); ++i) {
                const auto& p = r.points[i];
                const auto& st = trace[i];
                const double u2 = sd >= 0 ? st.u(sd) : 0.0;
                const double v2 = sd >= 0 ? st.v(sd) : 0.0;
                const double a2 = sd >= 0 ? st.a(sd) : 0.0;
                out << "T2," << p.step << "," << p.t << ","
                    << u2 << "," << v2 << "," << a2 << ","
                    << m2 * a2 << "\n";
            }
        }
        S("u_max_abs", umax);
        S("u_final", r.points.empty() ? 0.0 : r.points.back().ctrlDisp);
        return r.converged ? 0 : 3;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "inerter_td_probe exception: %s\n", e.what());
        return 2;
    }
}
