#include "fem_3d.hpp"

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
           / ("fem_tension_only_" + tag + "_" + std::to_string(stamp) + ".dat");
    std::ofstream out(p);
    out << body;
    return p;
}

// 三根索汇交节点 4：N1(-1,0)-N4、N4-N2(1,0)、N3(0,1)-N4。
// 在 N4 施加 Fx=+500 N、Fy=-1000 N：水平向右的那根索受压，其余两根受拉。
std::string threeCables(const std::string& extra = "",
                        const std::string& flag = "") {
    return "*NODE\n"
           "1 -1 0 0\n"
           "2 1 0 0\n"
           "3 0 1 0\n"
           "4 0 0 0\n"
           "*ET\n1 CABLE\n"
           "*MP\n1 E=200e9\n"
           "*R\n1 A=0.01 " + extra + "\n"
           "*TYPE,1\n*MAT,1\n*REAL,1\n"
           "*EN,1,1,4\n*EN,2,4,2\n*EN,3,3,4\n"
           "*BOUNDARY\n1 1-3\n2 1-3\n3 1-3\n4 3\n"
           "*CLOAD\n4 1 500\n4 2 -1000\n"
           + flag + "\n*END\n";
}

// 单索受拉测试：正的收缩/初应变让自由端产生缩短趋势，再叠加外拉力。
// 正确恢复轴力时必须扣回初应变项，末轮 N=+1e5 N（拉力），不能误判为
// -1e5 N 受压而退出。
std::string strainCable(bool shrinkage) {
    std::string body = "*NODE\n"
                       "1 0 0 0\n"
                       "2 1 0 0\n"
                       "*ET\n1 CABLE\n"
                       "*MP\n1 E=200e9\n"
                       "*R\n1 A=0.01 ";
    body += shrinkage ? "" : "ISTRN=1e-4";
    body += "\n";
    if (shrinkage) body += "*SHRINKAGE ECS=1e-4\n";
    body += "*TYPE,1\n*MAT,1\n*REAL,1\n"
            "*EN,1,1,2\n"
            "*BOUNDARY\n1 1-3\n2 2-3\n"
            "*CLOAD\n2 1 100000\n"
            "*CABLE_TENSION_ONLY\n*END\n";
    return body;
}

// 四索冗余体系：全激活时索 1/4 受压；先退出 1/4 后，已退出的索 4
// 在剩余位移下转为受拉，必须重新激活，最终活动集为 {2,3,4}。
// 几何与荷载按 EA=1 的无量纲算例缩放，EA=2e9 N 时位移约 +1.002/+0.175 mm。
std::string redundantFourCables() {
    return "*NODE\n"
           "1 0.22062072 1.24756569 0\n"
           "2 -0.94193864 0.80465423 0\n"
           "3 -0.46722349 -0.80827693 0\n"
           "4 0.13528555 -1.22043602 0\n"
           "5 0 0 0\n"
           "*ET\n1 CABLE\n"
           "*MP\n1 E=200e9\n"
           "*R\n1 A=0.01\n"
           "*TYPE,1\n*MAT,1\n*REAL,1\n"
           "*EN,1,1,5\n*EN,2,2,5\n*EN,3,3,5\n*EN,4,4,5\n"
           "*BOUNDARY\n1 1-3\n2 1-3\n3 1-3\n4 1-3\n5 3\n"
           "*CLOAD\n5 1 1.48388874e6\n5 2 6.3262964e5\n"
           "*CABLE_TENSION_ONLY MAX_ITER=10 TOL=1e-6\n*END\n";
}

bool rejects(const std::string& body, const std::string& needle) {
    auto p = writeCase("bad", body);
    bool threw = false;
    std::string what;
    try {
        (void)readModel3D(p.string());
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
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    auto p0 = writeCase("off", threeCables());
    Model3D m0 = readModel3D(p0.string());
    check(!m0.cableTensionOnly, "默认不启用只受拉（既有路径逐位不变）");
    const std::vector<double> u0 = solveModel3D(m0);
    check(lastSolveDiagnostics3D().tensionOnly == "off", "默认诊断 status=off");
    const double ea = 200e9 * 0.01;
    check(std::abs(u0[9] - 500.0 / (2.0 * ea)) < 1e-12,
          "关闭时两根水平索共同分担 +X 荷载");
    check(std::abs(u0[10] + 1000.0 / ea) < 1e-12,
          "关闭时竖向索独自承担 -Y 荷载");

    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    auto p1 = writeCase("on", threeCables("", "*CABLE_TENSION_ONLY"));
    Model3D m1 = readModel3D(p1.string());
    check(m1.cableTensionOnly && m1.inactiveCables.empty(),
          "*CABLE_TENSION_ONLY 解析为 opt-in 且初始全激活");
    const std::vector<double> u1 = solveModel3D(m1);
    const auto& sd = lastSolveDiagnostics3D();
    check(sd.tensionOnly == "converged" && sd.tensionOnlyRounds == 2,
          "只受拉活动集两轮收敛");
    check(sd.tensionOnlyDeactivated == "2", "受压索 2 退出刚度");
    check(std::abs(u1[9] - 500.0 / ea) < 1e-12,
          "退出后仅受拉索 1 承担 +X（位移翻倍）");
    check(std::abs(u1[10] + 1000.0 / ea) < 1e-12,
          "退出后竖向索 3 承担 -Y 不变");
    check(sd.tensionOnlyMinActiveN > 500.0, "末轮激活索最小轴力为拉力");

    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    auto p2 = writeCase("tuned", threeCables("", "*CABLE_TENSION_ONLY MAX_ITER=5 TOL=1e-3"));
    Model3D m2 = readModel3D(p2.string());
    check(m2.cableTensionOnlyMaxIter == 5 && m2.cableTensionOnlyTol == 1e-3,
          "MAX_ITER / TOL 可选字段解析");
    check(std::abs(solveModel3D(m2)[9] - 500.0 / ea) < 1e-12,
          "带容差参数仍收敛到同一活动集");

    // 初应变 / 收缩必须纳入轴力判据（否则会被误判为受压退出）
    for (const bool shrink : {false, true}) {
        lastSolveDiagnostics3D() = SolveDiagnostics3D{};
        const std::string tag = shrink ? "shrink" : "istrn";
        auto ps = writeCase(tag, strainCable(shrink));
        Model3D ms = readModel3D(ps.string());
        const std::vector<double> us = solveModel3D(ms);
        const auto& sds = lastSolveDiagnostics3D();
        const DofMap3D dms = buildDofMap3D(ms);
        const int ux = dms.safeDof(2, 0);
        check(sds.tensionOnly == "converged" && sds.tensionOnlyRounds == 1
              && sds.tensionOnlyDeactivated.empty(),
              std::string(tag) + "：初应变/收缩参与只受拉判据后保持激活");
        check(std::abs(us[ux] + 5e-5) < 1e-12,
              std::string(tag) + "：受拉平衡位移为 -5e-5 m");
        check(std::abs(sds.tensionOnlyMinActiveN - 1e5) < 1e-3,
              std::string(tag) + "：恢复轴力为 +1e5 N");
        std::error_code ec;
        std::filesystem::remove(ps, ec);
    }

    // 冗余索系：退出后允许重新激活，不能停在错误的单调活动集
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    auto pr = writeCase("reactivate", redundantFourCables());
    Model3D mr = readModel3D(pr.string());
    const std::vector<double> ur = solveModel3D(mr);
    const auto& sdr = lastSolveDiagnostics3D();
    const DofMap3D dmr = buildDofMap3D(mr);
    const int ux = dmr.safeDof(5, 0);
    const int uy = dmr.safeDof(5, 1);
    check(sdr.tensionOnly == "converged" && sdr.tensionOnlyRounds == 3,
          "冗余四索：活动集经退出/重激活三轮收敛");
    check(sdr.tensionOnlyDeactivated == "1",
          "冗余四索：最终仅索 1 退出，索 4 已重新激活");
    check(sdr.tensionOnlyMinActiveN > 8e4,
          "冗余四索：末轮全部激活索均受拉");
    check(std::abs(ur[ux] - 1.0017109008e-3) < 2e-8
              && std::abs(ur[uy] - 1.7459410163e-4) < 2e-8,
          "冗余四索：位移命中最终活动集 {2,3,4} 的闭式解");
    std::error_code er;
    std::filesystem::remove(pr, er);

    // 路由守卫：垂度/Ernst/阶段/无索/非法参数一律拒绝并指向 cable_stayed
    check(rejects(threeCables("W=100", "*CABLE_TENSION_ONLY"), "cable_stayed"),
          "带垂度 W= 拒绝并路由到 cable_stayed");
    check(rejects(threeCables("L0=1.5", "*CABLE_TENSION_ONLY"), "cable_stayed"),
          "带无应力索长 L0= 拒绝并路由到 cable_stayed");
    check(rejects(threeCables("", "*CABLE_TENSION_ONLY MAX_ITER=0"), "MAX_ITER"),
          "MAX_ITER 越界拒绝");
    check(rejects(threeCables("", "*CABLE_TENSION_ONLY BAD=1"), "不支持字段"),
          "未知字段拒绝");
    check(rejects(threeCables("", "*CABLE_TENSION_ONLY\n*STAGE\n1 CS1 DURATION=0"),
                  "cable_stayed"),
          "阶段模型 + 只受拉拒绝并路由到 cable_stayed");
    check(rejects("*NODE\n1 0 0 0\n2 1 0 0\n*ET\n1 BEAM\n*MP\n1 E=200e9\n"
                  "*R\n1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9\n"
                  "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*CABLE_TENSION_ONLY\n*END\n",
                  "至少含一根 CABLE"),
          "无 CABLE 单元时拒绝");

    // 全部索受压退出后结构失稳：明确报出活动集而非静默给零位移
    {
        auto p3 = writeCase("collapse",
            "*NODE\n1 -1 0 0\n2 1 0 0\n3 0 0 0\n"
            "*ET\n1 CABLE\n*MP\n1 E=200e9\n*R\n1 A=0.01\n"
            "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,3\n*EN,2,3,2\n"
            "*BOUNDARY\n1 1-3\n2 1-3\n3 3\n*CLOAD\n3 2 1000\n"
            "*CABLE_TENSION_ONLY\n*END\n");
        Model3D m3 = readModel3D(p3.string());
        bool threw = false;
        std::string what;
        try {
            (void)solveModel3D(m3);
        } catch (const std::exception& e) {
            threw = true;
            what = e.what();
        }
        check(threw && what.find("只受拉活动集迭代") != std::string::npos,
              "全索受压退出后零刚度显式报错");
        std::error_code ec;
        std::filesystem::remove(p3, ec);
    }

    for (const auto& p : {p0, p1, p2}) {
        std::error_code ec;
        std::filesystem::remove(p, ec);
    }
    std::cout << (failures ? "SOME TESTS FAILED: " : "ALL TESTS PASSED: ")
              << failures << " failure(s)\n";
    return failures ? 1 : 0;
}
