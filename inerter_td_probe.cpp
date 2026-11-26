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
//
// 力学：Fref 来自 *.dat 的 *CLOAD（与 solveModel3D 同口径）；
//   Fext(t)=FAMP*Fref*sin(2π·CYCLES·t/TEND)。
//   一致质量矩阵（默认）才能装配 INERTER 的非对角质量。
//
// 输出 CSV（无表头，逗号分隔）：
//   T,<step>,<t>,<lambda>,<u>,<v>,<a>,<residual>,<iter>
//   S,<key>,<value>   （控制量诊断：m_total/f_closed/umax 等）
#include "dynamic_newmark_3d.hpp"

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

        fem::NewmarkResult3D r = fem::solveNewmarkDynamic3D(m, opt);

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
        S("u_max_abs", umax);
        S("u_final", r.points.empty() ? 0.0 : r.points.back().ctrlDisp);
        return r.converged ? 0 : 3;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "inerter_td_probe exception: %s\n", e.what());
        return 2;
    }
}
