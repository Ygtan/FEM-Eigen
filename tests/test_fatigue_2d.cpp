// ============================================================
// 2D 疲劳循环退化（*STAGE FATIGUE=1 + *FATIGUE2D）测试
//
// 口径：Miner 线性累积损伤 D = Σ n_i/N_i，E_eff = E·(1−D)（唯象）。
// 覆盖：S-N 两段折线/截止限/损伤求和、dat 解析与阶段折减闭式锚点（全折减
// 位移 ×1/(1−D)）、跨阶段保持、明细段文本、默认零污染、解析期与求解期负向。
// ============================================================

#include "fem_2d.hpp"
#include "fatigue_2d.hpp"
#include "fatigue_output_2d.hpp"
#include "stage_output_2d.hpp"
#include "test_common.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace fem;

namespace {

constexpr double E2 = 3.0e10;   // Pa
constexpr double A2 = 0.18;     // m^2
constexpr double I2 = 0.0054;   // m^4
constexpr double L2 = 10.0;     // m
constexpr double P2 = 1000.0;   // N

void expect(bool ok, const std::string& name) {
    check(name, ok ? 1.0 : 0.0, 1.0, 0.0);
}

template <typename Fn>
bool throwsWith(Fn&& fn, const std::string& keyword) {
    try {
        fn();
    } catch (const std::exception& e) {
        return std::string(e.what()).find(keyword) != std::string::npos;
    }
    return false;
}

double vMid(const std::vector<StageResult>& stages, std::size_t idx = 0) {
    // 节点 2 是 y 向（dof 2）；节点按 id 升序编号，故 3*1+1
    return stages.at(idx).U(3 * 1 + 1);
}

std::string baseDat(const std::string& stageBody,
                    const std::string& extraAfterLoad = "") {
    std::ostringstream os;
    os << "*TITLE\nfatigue probe\n*NODE\n"
       << "1 0.0 0.0\n2 5.0 0.0\n3 10.0 0.0\n"
       << "*ET\n1 BEAM\n*MP\n1 E=" << E2 << "\n"
       << "*R\n1 A=" << A2 << " I=" << I2 << " WT=0.09 WB=0.09\n"
       << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
       << "*BOUNDARY\n1 1 0.0\n1 2 0.0\n3 2 0.0\n"
       << "*STAGE\n" << stageBody << "\n"
       << "*STAGE_LOAD\n1 NODE=2 DOF=2 VALUE=-" << P2 << "\n"
       << extraAfterLoad
       << "*END\n";
    return os.str();
}

// 两单元均 D=0.5 的谱（Δσ=Δσ_C=120MPa、N=1e6、N_C=2e6、m=3）
const char* kFatD05 =
    "*FATIGUE2D\n"
    "SNC=120e6 M=3.0 NC=2e6\n"
    "ELEM=1 DSIG=120e6 N=1e6\n"
    "ELEM=2 DSIG=120e6 N=1e6\n";

struct Probe {
    std::filesystem::path dir;
    explicit Probe(const std::string& tag) {
        const auto stamp =
            std::chrono::steady_clock::now().time_since_epoch().count();
        dir = std::filesystem::temp_directory_path()
            / ("fem_fatigue2d_" + tag + "_" + std::to_string(stamp));
        std::filesystem::create_directories(dir);
    }
    ~Probe() {
        std::error_code ec;
        std::filesystem::remove_all(dir, ec);
    }
    std::filesystem::path write(const std::string& name,
                                const std::string& text) const {
        const auto p = dir / name;
        std::ofstream out(p);
        out << text;
        return p;
    }
};

void testSnCurve() {
    std::printf("\n[1] S-N 曲线与 Miner 损伤（纯函数）\n");
    FatigueSNCurve2D c;
    c.sigmaC = 120e6; c.m = 3.0; c.nC = 2.0e6;
    check("单段 Δσ=Δσ_C → N=N_C", fatigueCyclesToFailure2D(c, 120e6), 2.0e6, 1e-12);
    check("单段 Δσ=Δσ_C/2 → N=8N_C", fatigueCyclesToFailure2D(c, 60e6), 16.0e6, 1e-12);

    FatigueSNCurve2D k = c;
    k.hasKnee = true; k.sigmaD = 60e6; k.nD = 16e6; k.mBeyond = 5.0;
    check("两段 Δσ=Δσ_D → N=N_D", fatigueCyclesToFailure2D(k, 60e6), 16.0e6, 1e-12);
    check("两段 Δσ=Δσ_D/2 → N=N_D·2^m2",
          fatigueCyclesToFailure2D(k, 30e6), 16.0e6 * 32.0, 1e-12);

    FatigueSNCurve2D lim = k;
    lim.hasLimit = true; lim.sigmaL = 40e6;
    expect(std::isinf(fatigueCyclesToFailure2D(lim, 30e6)),
           "截止限以下为无限寿命");

    const std::vector<FatigueBin2D> bins = {{120e6, 0.5e6}, {60e6, 8e6}};
    check("Miner 两档 D=0.25+0.5=0.75", fatigueDamage2D(c, bins), 0.75, 1e-12);
    const std::vector<FatigueBin2D> binsLim = {{120e6, 1e6}, {30e6, 1e12}};
    check("截止限以下档不计损伤 D=0.5", fatigueDamage2D(lim, binsLim), 0.5, 1e-12);
    expect(throwsWith([] { fatigueCyclesToFailure2D(FatigueSNCurve2D{}, 1.0e6); },
                      "S-N"),
           "空曲线参数拒绝");
    expect(throwsWith([&] { fatigueDamage2D(c, {{-1.0, 1.0}}); }, "应力幅"),
           "非正应力幅拒绝");
}

void testDatParseAndSolve() {
    std::printf("\n[2] .dat 解析 + 阶段折减闭式锚点\n");
    Probe probe("solve");

    // 基准：无疲劳（闭式 δ=PL³/(48EI)）
    const auto pBase = probe.write("base.dat", baseDat("1 ACTIVE=1-2 TIME=100"));
    Model2D mBase = readModel2D(pBase.string());
    expect(!mBase.fatigueCurveReady && mBase.fatigueBins.empty()
               && !mBase.stages[0].fatigue,
           "无 FATIGUE 关键字 → 疲劳字段全空（默认零污染）");
    const auto sBase = solveModel2DStages(mBase);
    const double exact = -P2 * L2 * L2 * L2 / (48.0 * E2 * I2);
    check("无疲劳 跨中挠度 δ=PL³/(48EI)", vMid(sBase), exact, 1e-10);
    expect(sBase[0].fatigue.empty(), "无疲劳阶段 fatigue 明细为空");
    const std::string fBase = formatStageFatigueSection2D(sBase);
    expect(fBase.find("ERROR=no_stage_fatigue") != std::string::npos
               && fBase.find("DAMAGE_STAGE=") == std::string::npos,
           "无疲劳 → 明细段 ERROR=no_stage_fatigue 且无零值行");

    // 全折减 D=0.5（两单元同折）→ 整体 EI 减半 → 位移恰为 ×2
    const auto pHalf = probe.write(
        "half.dat", baseDat("1 ACTIVE=1-2 TIME=100 FATIGUE=1", kFatD05));
    Model2D mHalf = readModel2D(pHalf.string());
    expect(mHalf.fatigueCurveReady && mHalf.stages[0].fatigue
               && mHalf.fatigueBins.size() == 2,
           "FATIGUE=1 + *FATIGUE2D 解析为曲线/谱档/阶段开关");
    const auto sHalf = solveModel2DStages(mHalf);
    check("D=0.5 全单元折减 → 跨中挠度 ×2", vMid(sHalf), 2.0 * exact, 1e-9);
    expect(sHalf[0].fatigue.size() == 2, "明细含 2 个单元行");
    bool rowOk = true;
    for (const auto& r : sHalf[0].fatigue) {
        rowOk = rowOk && std::abs(r.damageStage - 0.5) < 1e-12
            && std::abs(r.damageTotal - 0.5) < 1e-12
            && std::abs(r.eBase - E2) < 1e-6
            && std::abs(r.eEff - 0.5 * E2) < 1e-6;
    }
    expect(rowOk, "逐单元 D=0.5 / E_BASE=3e10 / E_EFF=1.5e10");
    const std::string fHalf = formatStageFatigueSection2D(sHalf);
    expect(fHalf.find("[FATIGUE2D]") == 0
               && fHalf.find("DAMAGE_STAGE=0.5") != std::string::npos
               && fHalf.find("E_EFF=15000000000") != std::string::npos
               && fHalf.find("STAGE1 E1") != std::string::npos,
           "明细段 [FATIGUE2D] 含 D 与 E_EFF 数值");
    expect(formatStageResults2D(mHalf, sHalf).find("STAGE 1") != std::string::npos,
           "阶段结果文本仍含 STAGE 1");

    // 只用部分单元：仅单元 1 折减 → 位移介于 base 与 ×2 之间（非对称）
    const std::string fatOne =
        "*FATIGUE2D\nSNC=120e6 M=3.0 NC=2e6\nELEM=1 DSIG=120e6 N=1e6\n";
    const auto pOne = probe.write(
        "one.dat", baseDat("1 ACTIVE=1-2 TIME=100 FATIGUE=1", fatOne));
    Model2D mOne = readModel2D(pOne.string());
    const auto sOne = solveModel2DStages(mOne);
    const double vOne = vMid(sOne);
    expect(sOne[0].fatigue.size() == 1 && sOne[0].fatigue[0].elem == 1
               && std::abs(vOne) > std::abs(exact)
               && std::abs(vOne) < 2.0 * std::abs(exact),
           "仅单元 1 折减：只 1 行明细且位移介于 base 与 ×2");
    expect(std::abs(sOne[0].U(3 * 2 + 1) - sBase[0].U(3 * 2 + 1)) < 1e-15,
           "未折减的节点 3 位移不变（支座约束）");

    // 两档叠加：D=0.25 + 0.25 = 0.5 → 与单档 0.5 同解
    const std::string fatTwo =
        "*FATIGUE2D\nSNC=120e6 M=3.0 NC=2e6\n"
        "ELEM=1 DSIG=120e6 N=0.5e6\nELEM=2 DSIG=120e6 N=0.5e6\n"
        "ELEM=1 DSIG=60e6 N=4e6\nELEM=2 DSIG=60e6 N=4e6\n";
    const auto pTwo = probe.write(
        "two.dat", baseDat("1 ACTIVE=1-2 TIME=100 FATIGUE=1", fatTwo));
    Model2D mTwo = readModel2D(pTwo.string());
    expect(mTwo.fatigueBins.at(1).size() == 2, "同单元两条谱档均被读入");
    const auto sTwo = solveModel2DStages(mTwo);
    check("两档 D=0.25+0.25 与单档 0.5 同位移",
          vMid(sTwo), vMid(sHalf), 1e-9);
    expect(std::abs(sTwo[0].fatigue[0].damageStage - 0.5) < 1e-12,
           "两档 D 求和为 0.5");
}

void testMultiStagePersistence() {
    std::printf("\n[3] 折减跨阶段保持 & 截止限\n");
    Probe probe("stage");
    // 阶段 1 折减 D=0.5；阶段 2 无 FATIGUE 但累计荷载不变 → 折减保持、
    // 两阶段位移均为 2× 无疲劳
    const auto pBase = probe.write(
        "mbase.dat", baseDat("1 ACTIVE=1-2 TIME=100\n2 TIME=200"));
    const auto sBase = solveModel2DStages(readModel2D(pBase.string()));
    const double exact = -P2 * L2 * L2 * L2 / (48.0 * E2 * I2);
    expect(sBase.size() == 2, "基准两阶段解析");
    check("基准阶段 2 位移等于阶段 1", vMid(sBase, 1), vMid(sBase, 0), 1e-12);

    const auto pFat = probe.write(
        "mfat.dat",
        baseDat("1 ACTIVE=1-2 TIME=100 FATIGUE=1\n2 TIME=200", kFatD05));
    const auto sFat = solveModel2DStages(readModel2D(pFat.string()));
    expect(sFat.size() == 2, "疲劳模型两阶段解析");
    check("阶段 1 折减 D=0.5 → 位移 ×2", vMid(sFat, 0), 2.0 * exact, 1e-9);
    check("阶段 2 折减保持 → 位移仍 ×2", vMid(sFat, 1), 2.0 * exact, 1e-9);
    expect(sFat[1].fatigue.empty(), "阶段 2 无 FATIGUE=1 → 不重复出明细行");

    // 截止限：档在无限寿命区 → D=0，位移不变，但明细仍如实记行（E_EFF=E_BASE）
    const std::string fatLim =
        "*FATIGUE2D\nSNC=120e6 M=3.0 NC=2e6 DSL=100e6\n"
        "ELEM=1 DSIG=60e6 N=1e9\nELEM=2 DSIG=60e6 N=1e9\n";
    const auto pLim = probe.write(
        "lim.dat", baseDat("1 ACTIVE=1-2 TIME=100 FATIGUE=1", fatLim));
    const auto sLim = solveModel2DStages(readModel2D(pLim.string()));
    check("截止限以下档 D=0 → 位移不变", vMid(sLim), exact, 1e-10);
    bool zeroOk = sLim[0].fatigue.size() == 2;
    for (const auto& r : sLim[0].fatigue)
        zeroOk = zeroOk && r.damageStage == 0.0 && r.damageTotal == 0.0
            && r.eEff == r.eBase;
    expect(zeroOk, "截止限以下 → D=0、E_EFF=E_BASE、明细仍记行");
}

void testParseRejects() {
    std::printf("\n[4] 解析期负向（中文拒绝）\n");
    Probe probe("parse");
    auto expectReject = [&](const std::string& name, const std::string& stageBody,
                            const std::string& extra, const std::string& keyword) {
        const auto p = probe.write(name + ".dat", baseDat(stageBody, extra));
        expect(throwsWith([&] { Model2D bad = readModel2D(p.string()); }, keyword),
               name + " 拒绝（含「" + keyword + "」）");
    };
    expectReject("stage_fatigue_2", "1 ACTIVE=1-2 FATIGUE=2", "", "FATIGUE=");
    expectReject("no_data", "1 ACTIVE=1-2 FATIGUE=1", "", "*FATIGUE2D");
    expectReject("data_no_stage", "1 ACTIVE=1-2", kFatD05, "没有");
    expectReject("only_bins", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nELEM=1 DSIG=120e6 N=1e6\n", "S-N");
    expectReject("only_curve", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0\n", "谱档");
    expectReject("unknown_key", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0\nELEM=1 DSIG=120e6 N=1e6 FOO=1\n",
                 "未知键");
    expectReject("unknown_curve_key", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0 XYZ=1\nELEM=1 DSIG=120e6 N=1e6\n",
                 "未知键");
    expectReject("curve_missing_m", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6\nELEM=1 DSIG=120e6 N=1e6\n", "缺必填键");
    expectReject("knee_partial", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0 DSD=60e6\n"
                 "ELEM=1 DSIG=120e6 N=1e6\n", "同时");
    expectReject("knee_mismatch", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0 NC=2e6 DSD=60e6 ND=1e6 M2=5\n"
                 "ELEM=1 DSIG=120e6 N=1e6\n", "自洽");
    expectReject("dsd_gt_snc", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=100e6 M=3.0 DSD=120e6 ND=2e6 M2=5\n"
                 "ELEM=1 DSIG=100e6 N=1e6\n", "DSD");
    expectReject("dsl_gt_snc", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0 DSL=200e6\n"
                 "ELEM=1 DSIG=120e6 N=1e6\n", "DSL");
    expectReject("elem_unknown", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0\nELEM=99 DSIG=120e6 N=1e6\n",
                 "不存在的单元");
    expectReject("two_fatigue_stages",
                 "1 ACTIVE=1-2 FATIGUE=1\n2 TIME=50 FATIGUE=1", kFatD05, "只能给一个");
    expectReject("dsig_zero", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0\nELEM=1 DSIG=0 N=1e6\n", "DSIG");
    expectReject("n_zero", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0\nELEM=1 DSIG=120e6 N=0\n", "N（");
    expectReject("two_curves", "1 ACTIVE=1-2 FATIGUE=1",
                 "*FATIGUE2D\nSNC=120e6 M=3.0\nSNC=100e6 M=3.0\n"
                 "ELEM=1 DSIG=120e6 N=1e6\n", "只能写一条");
}

void testSolveRejects() {
    std::printf("\n[5] 求解期负向（D≥1 / 单元未激活）\n");
    Probe probe("solve_reject");
    // D = n/N = 4e6/2e6 = 2 ≥ 1 → 拒绝（E_eff 非正）
    const std::string fatD2 =
        "*FATIGUE2D\nSNC=120e6 M=3.0 NC=2e6\nELEM=1 DSIG=120e6 N=4e6\n";
    const auto p1 = probe.write(
        "d2.dat", baseDat("1 ACTIVE=1-2 TIME=100 FATIGUE=1", fatD2));
    expect(throwsWith([&] {
               const auto m = readModel2D(p1.string());
               const auto r = solveModel2DStages(m);
               (void)r;
           }, "≥ 1"),
           "D=2 ≥ 1 拒绝退化（不输出负模量）");

    // 阶段只激活单元 1，但谱档写了未激活的单元 2 → 拒绝
    const auto p2 = probe.write(
        "inactive.dat", baseDat("1 ACTIVE=1 TIME=100 FATIGUE=1", kFatD05));
    expect(throwsWith([&] {
               const auto m = readModel2D(p2.string());
               const auto r = solveModel2DStages(m);
               (void)r;
           }, "未激活"),
           "谱档单元在 FATIGUE=1 阶段未激活拒绝");
}

}  // namespace

int main() {
    setupConsoleUTF8();
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    std::printf("========== 2D 疲劳循环退化测试 ==========\n");
    try {
        testSnCurve();
        testDatParseAndSolve();
        testMultiStagePersistence();
        testParseRejects();
        testSolveRejects();
    } catch (const std::exception& e) {
        std::printf("\n[ERROR] 异常: %s\n", e.what());
        ++g_fail;
    }
    std::printf("\n====================================\n");
    std::printf("通过 %d 项，失败 %d 项\n", g_pass, g_fail);
    if (g_fail != 0) {
        std::printf("结果：FAIL\n");
        return 1;
    }
    std::printf("结果：ALL PASS\n");
    return 0;
}
