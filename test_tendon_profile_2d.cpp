#include "fem_2d.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace fem;
namespace {
int failures = 0;
void check(bool ok, const std::string& name) {
    std::cout << (ok ? "[PASS] " : "[FAIL] ") << name << "\n";
    if (!ok) ++failures;
}
std::filesystem::path writeCase(const std::string& tag, const std::string& body) {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    auto p = std::filesystem::temp_directory_path()
           / ("fem_tendon_profile_" + tag + "_" + std::to_string(stamp) + ".dat");
    std::ofstream out(p); out << body; return p;
}
bool rejects(const std::string& body, const std::string& needle) {
    auto p = writeCase("bad", body); bool ok = false; std::string msg;
    try { (void)readModel2D(p.string()); }
    catch (const std::exception& e) { ok = true; msg = e.what(); }
    std::error_code ec; std::filesystem::remove(p, ec);
    return ok && msg.find(needle) != std::string::npos;
}
}

int main() {
    const std::string base = R"(*TITLE
tendon profile
*NODE
1 0 0
2 5 0
3 10 0
*ET
1 BEAM
*MP
1 E=3.45e10 DENS=0
*R
1 A=0.1 I=0.01 WT=0.02 WB=0.02
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
1 1-2 0
3 2 0
*PRESTRESS
1 ELEM=1-2 P=1000000 E1=9 E2=9 F=4 LOSS=1 METHOD=TENDON APS=0.001 EPS=195e9 PROFILE=-1.2,-0.2,-0.8
*END
)";
    auto p = writeCase("ok", base);
    bool coordinates = false;
    try {
        Model2D m = readModel2D(p.string());
        // 内核旧约定 e 向下为正；PROFILE 非空时必须覆盖 E1/E2/F=9/9/4。
        coordinates = m.nodes.size() == 6
            && std::abs(m.nodes.at(4)[1] - 1.2) < 1e-10
            && std::abs(m.nodes.at(5)[1] - 0.2) < 1e-10
            && std::abs(m.nodes.at(6)[1] - 0.8) < 1e-10
            && m.prestresses.size() == 1 && m.prestresses[0].profile.size() == 3;
    } catch (const std::exception& e) { std::cerr << e.what() << "\n"; }
    std::error_code ec; std::filesystem::remove(p, ec);
    check(coordinates, "PROFILE 覆盖 E1/E2/F 并生成对应偏心筋节点");

    auto replace = [&](const std::string& a, const std::string& b) {
        std::string s = base; const auto pos = s.find(a);
        if (pos != std::string::npos) s.replace(pos, a.size(), b); return s;
    };
    check(rejects(replace("PROFILE=-1.2,-0.2,-0.8", "PROFILE=-1.2,-0.2"),
                  "节点数"), "PROFILE 点数不足必须拒绝");
    check(rejects(replace("METHOD=TENDON", "METHOD=EQUIV"),
                  "仅支持 METHOD=TENDON"), "PROFILE 配 EQUIV 必须拒绝");
    check(rejects(replace("PROFILE=-1.2,-0.2,-0.8", "PROFILE=-1.2,nan,-0.8"),
                  "非有限"), "PROFILE 非有限值必须拒绝");
    if (failures) return 1;
    std::cout << "ALL PASS — explicit per-node tendon profile\n";
    return 0;
}
