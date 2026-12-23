// 二维输入身份与宏展开守卫：与 3D test_input_guard_3d.cpp 对齐。
// 重复节点后写会静默覆盖坐标、重复单元号会静默叠加刚度，旧版 2D 读入器
// 对此一律放行且退出码 0；这些反例钉死该行为不再出现。
#include "fem_2d.hpp"

#include <chrono>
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
           / ("fem_input_guard_2d_" + tag + "_" + std::to_string(stamp) + ".dat");
    std::ofstream out(p);
    out << body;
    return p;
}

bool rejects(const std::string& body, const std::string& needle) {
    auto p = writeCase("bad", body);
    bool threw = false;
    std::string what;
    try {
        (void)readModel2D(p.string());
    } catch (const std::exception& e) {
        threw = true;
        what = e.what();
    }
    std::error_code ec;
    std::filesystem::remove(p, ec);
    if (threw && what.find(needle) == std::string::npos)
        std::cerr << "unexpected diagnostic: " << what << "\n";
    return threw && what.find(needle) != std::string::npos;
}
} // namespace

int main() {
    const std::string base = R"(*NODE
1 0 0
2 2 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 I=1e-8 WT=1e-5 WB=1e-5 H=0.1
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*BOUNDARY
1 1-3 0.0
*CLOAD
2 2 -1000
*END
)";

    const auto validPath = writeCase("valid", base);
    bool valid = false;
    try {
        const Model2D m = readModel2D(validPath.string());
        valid = (m.nodes.size() == 2 && m.elements.size() == 1);
    } catch (const std::exception& e) {
        std::cerr << "valid case threw: " << e.what() << "\n";
    }
    std::error_code ec;
    std::filesystem::remove(validPath, ec);
    check(valid, "正常输入仍可读取");

    check(rejects(R"(*NODE
1 0 0
2 2 0
2 4 0
*END
)", "重复节点编号 2"), "*NODE 重复节点编号必须拒绝");

    check(rejects(R"(*NODE
1 0 0
2 2 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 I=1e-8 WT=1e-5 WB=1e-5 H=0.1
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,1,1,2
*END
)", "重复单元编号 1"), "*EN 重复单元编号必须拒绝");

    check(rejects(R"(*ELEMENT, TYPE=BEAM, E=200e9, A=0.01, I=1e-8, WT=1e-5, WB=1e-5, H=0.1
1 1 2
1 1 2
*END
)", "重复单元编号 1"), "旧式 *ELEMENT 重复单元编号必须拒绝");

    check(rejects("*NODE\n1 nan 0\n*END\n", "NODE 行格式错误"), "节点 NaN 坐标必须拒绝");
    check(rejects("*NODE\n1 inf 0\n*END\n", "NODE 行格式错误"), "节点 Inf 坐标必须拒绝");

    // 紧凑写法 *DO 正常展开仍可用；越界展开必须显式失败而不是 OOM。
    const std::string doLoop = R"(*NODE
1 0 0
1002 2 0
*FILL 1 1002
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 I=1e-8 WT=1e-5 WB=1e-5 H=0.1
*TYPE,1
*MAT,1
*REAL,1
*DO I 1 2
*EN,I,I,I+1
*ENDDO
*END
)";
    const auto doPath = writeCase("do_ok", doLoop);
    bool doOk = false;
    try {
        const Model2D m = readModel2D(doPath.string());
        doOk = (m.nodes.size() == 1002 && m.elements.size() == 2);
    } catch (const std::exception& e) {
        std::cerr << "valid *DO threw: " << e.what() << "\n";
    }
    std::filesystem::remove(doPath, ec);
    check(doOk, "*DO 正常展开仍可读取");

    check(rejects(R"(*NODE
1 0 0
2 2 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 I=1e-8 WT=1e-5 WB=1e-5 H=0.1
*TYPE,1
*MAT,1
*REAL,1
*DO I 1 1000001
*EN,I,1,2
*ENDDO
*END
)", "展开次数超过上限"), "*DO 超过展开上限必须拒绝");

    if (failures) {
        std::cerr << failures << " 2D input guard checks failed\n";
        return 1;
    }
    std::cout << "ALL PASS — 2D input identity and macro expansion guards\n";
    return 0;
}
