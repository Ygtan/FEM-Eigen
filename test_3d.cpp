// ============================================================
// 3D + 统一内核 解析解断言测试
// ============================================================

#include "fem_3d.hpp"
#include "fem_2d.hpp"
#include "test_common.hpp"

#include <cmath>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

using namespace fem;

namespace {


void checkMat(const std::string& name, const DenseMat& got, const DenseMat& exp, double tol = 1e-9) {
    if (got.rows() != exp.rows() || got.cols() != exp.cols()) {
        std::printf("  [FAIL] %-44s 尺寸不符 got=%dx%d exp=%dx%d\n",
                    name.c_str(), static_cast<int>(got.rows()), static_cast<int>(got.cols()),
                    static_cast<int>(exp.rows()), static_cast<int>(exp.cols()));
        ++g_fail;
        return;
    }
    const double denom = std::max(1.0, exp.cwiseAbs().maxCoeff());
    const double rel = (got - exp).cwiseAbs().maxCoeff() / denom;
    if (rel <= tol) {
        ++g_pass;
        std::printf("  [PASS] %-44s maxRel=%.2e\n", name.c_str(), rel);
    } else {
        ++g_fail;
        std::printf("  [FAIL] %-44s maxRel=%.2e (tol=%.0e)\n", name.c_str(), rel, tol);
    }
}

void test3DTemperatureProfile() {
    std::printf("\n[3D-12] 规范折线温度梯度（*TEMP_PROFILE + *TEMP_SECTION + 阶段）\n");
    const double h = 2.0, bw = 8.0, tw = 0.4, tf = 0.25;
    const double E_c = 3.45e10, alpha = 1.0e-5;
    const double A = bw * h - (bw - 2.0 * tw) * (h - 2.0 * tf);
    const double I = bw * h * h * h / 12.0
                   - (bw - 2.0 * tw) * std::pow(h - 2.0 * tf, 3) / 12.0;
    const double G = E_c / 2.6, J = 20.0;
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto base = "fem_temp_profile_3d_" + std::to_string(stamp);
    const auto dir = std::filesystem::temp_directory_path();
    const auto p_static = dir / (base + "_static.dat");
    const auto p_stage = dir / (base + "_stage.dat");
    const auto p_simple = dir / (base + "_simple.dat");
    const std::string common =
        "*NODE\n1 0 0 0\n2 10 0 0\n*ET\n1 BEAM\n*MP\n1 E=" + std::to_string(E_c)
        + " DENS=0\n*R\n1 A=" + std::to_string(A) + " IY=" + std::to_string(I)
        + " IZ=" + std::to_string(I) + " J=" + std::to_string(J)
        + " G=" + std::to_string(G) + " ALPHA=" + std::to_string(alpha)
        + " H=" + std::to_string(h)
        + "\n*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
          "*TEMP_SECTION\n1 0 8\n1 0.25 8\n1 0.25 0.8\n"
          "1 1.75 0.8\n1 1.75 8\n1 2.0 8\n"
          "*BOUNDARY\n1 1-6 0\n2 1-6 0\n";
    {
        std::ofstream out(p_static);
        out << common << "*TEMP_PROFILE\nALL T1=14 T2=5.5 A=0.10 B=0.30 H=2.0\n*END\n";
    }
    {
        std::ofstream out(p_stage);
        out << common << "*STAGE\n1 ACTIVE=1\n"
            "*STAGE_TEMP_PROFILE\n1 ALL T1=14 T2=5.5 A=0.10 B=0.30 H=2.0\n*END\n";
    }

    const int nref = 200000;
    double nInt = 0.0, mInt = 0.0;
    const double dzr = 0.30 / nref;
    for (int i = 0; i < nref; ++i) {
        const double z = (i + 0.5) * dzr;
        const double T = z <= 0.10 ? 14.0 + (5.5 - 14.0) * z / 0.10
                                   : 5.5 * (0.30 - z) / 0.20;
        const double w = (z <= tf || z >= h - tf) ? bw : 2.0 * tw;
        nInt += w * T * dzr;
        mInt += w * T * (h / 2.0 - z) * dzr;
    }
    const double N_th = E_c * alpha * nInt;
    const double M_th = E_c * alpha * mInt;

    Model3D m = readModel3D(p_static.string());
    check("3D *TEMP_SECTION 解析为 6 个宽度控制点",
          m.tempSectionWidths.count(1) && m.tempSectionWidths[1].size() == 6,
          1.0, 0.0);
    const auto U = solveModel3D(m);
    const DofMap3D dm = buildDofMap3D(m);
    const auto fl = beam3DLocalEndForces(m, dm, m.elements[0], U);
    const auto f = beamEndForcesAt(fl, 12, 1);
    check("3D 箱形热轴力 = Eα∫b(z)T(z)dz", -f.N, N_th, 2e-5);
    check("3D 箱形热弯矩 = Eα∫b(z)T(z)y(z)dz", -f.My, M_th, 2e-5);

    Model3D mrev = m;
    mrev.tempProfiles[0].T1 = -7.0;
    mrev.tempProfiles[0].T2 = -2.75;
    const auto Ur = solveModel3D(mrev);
    const auto fr = beamEndForcesAt(beam3DLocalEndForces(mrev, dm, mrev.elements[0], Ur), 12, 1);
    check("3D 反温差热轴力 = -0.5 正温差", -fr.N, -0.5 * N_th, 2e-5);
    check("3D 反温差热弯矩 = -0.5 正温差", -fr.My, -0.5 * M_th, 2e-5);

    Model3D ms = readModel3D(p_stage.string());
    const auto stages = solveModel3DStages(ms);
    const auto fin = compute3DFinalStageBeamForces(ms, stages);
    double n_st = 0.0, my_st = 0.0;
    for (const auto& row : fin)
        if (row.elem == 1 && row.end == 1) { n_st = row.N; my_st = row.My; }
    check("3D *STAGE_TEMP_PROFILE 与顶层 N 一致", n_st, -N_th, 2e-5);
    check("3D *STAGE_TEMP_PROFILE 与顶层 My 一致", my_st, -M_th, 2e-5);

    // 简支两单元：自由热膨胀+曲率，端部内力应为 0，跨中挠度 = κL²/8。
    {
        std::ofstream out(p_simple);
        out << "*NODE\n1 0 0 0\n2 5 0 0\n3 10 0 0\n*ET\n1 BEAM\n*MP\n1 E="
            << E_c << " DENS=0\n*R\n1 A=" << A << " IY=" << I << " IZ=" << I
            << " J=" << J << " G=" << G << " ALPHA=" << alpha << " H=" << h
            << "\n*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
               "*TEMP_SECTION\n1 0 8\n1 0.25 8\n1 0.25 0.8\n"
               "1 1.75 0.8\n1 1.75 8\n1 2.0 8\n*BOUNDARY\n"
               "1 1-4 0\n1 6 0\n2 2 0\n2 4 0\n2 6 0\n3 2-4 0\n3 6 0\n"
               "*TEMP_PROFILE\nALL T1=14 T2=5.5 A=0.10 B=0.30 H=2.0\n*END\n";
    }
    Model3D msp = readModel3D(p_simple.string());
    const auto Usp = solveModel3D(msp);
    const DofMap3D dsp = buildDofMap3D(msp);
    for (const auto& e : msp.elements) {
        const auto fsp = beamEndForcesAt(
            beam3DLocalEndForces(msp, dsp, e, Usp), 12, 1);
        check("3D 简支热梯度内部 N≈0（单元 " + std::to_string(e.id) + "）",
              std::abs(fsp.N) / std::max(1.0, N_th), 0.0, 1e-8);
        check("3D 简支热梯度内部 My≈0（单元 " + std::to_string(e.id) + "）",
              std::abs(fsp.My) / std::max(1.0, M_th), 0.0, 1e-8);
    }
    const double w_mid = Usp[dsp.safeDof(2, 2)];
    const double kappa = M_th / (E_c * I);
    check("3D 简支跨中挠度 = |κ|L²/8", std::abs(w_mid),
          std::abs(kappa) * 100.0 / 8.0, 1e-5);

    // 顶层 *TEMP_PROFILE 不得在阶段模型中被静默忽略：readModel3D 必须拒绝。
    bool rejected = false;
    const auto p_bad = dir / (base + "_bad.dat");
    {
        std::ofstream out(p_bad);
        out << common << "*STAGE\n1 ACTIVE=1\n"
            "*TEMP_PROFILE\nALL T1=14 T2=5.5 A=0.10 B=0.30 H=2.0\n*END\n";
    }
    try { (void)readModel3D(p_bad.string()); }
    catch (const std::exception&) { rejected = true; }
    check("3D 阶段模型顶层 TEMP_PROFILE 显式拒绝", rejected ? 1.0 : 0.0, 1.0);
    std::error_code ec;
    for (const auto& p : {p_static, p_stage, p_simple, p_bad}) std::filesystem::remove(p, ec);
}

void test3DStageElementLoad() {
    std::printf("\n[3D-12c] 施工阶段单元分布荷载（*STAGE_ELEMENT_LOAD / *STAGE_UNLOAD ELEM=）\n");
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path();
    const double L = 10.0, E = 3.0e10, A = 0.25, I = 1.0, q = 10000.0;
    const std::string head =
        "*NODE\n1 0 0 0\n2 10 0 0\n"
        "*ET\n1 BEAM\n*MP\n1 E=3e10 DENS=0\n"
        "*R\n1 A=0.25 IY=1 IZ=1 J=0.1 G=1.25e10\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
        "*BOUNDARY\n1 1-6 0\n";
    auto writeModel = [&](const std::string& tag, const std::string& tail) {
        const auto p = dir / ("stage_elemload_" + tag + "_" + std::to_string(stamp) + ".dat");
        { std::ofstream out(p); out << head << tail << "\n*END\n"; }
        return p;
    };
    const std::string baseStage = "*STAGE\n1 ACTIVE=1\n2\n";
    const auto p_ok = writeModel("ok", baseStage +
        "*STAGE_ELEMENT_LOAD\n1 ELEM=1 DIR=GZ Q1=-10000 Q2=-10000\n"
        "*STAGE_UNLOAD\n2 ELEM=1");
    Model3D m = readModel3D(p_ok.string());
    check("3D *STAGE_ELEMENT_LOAD / *STAGE_UNLOAD ELEM= 解析",
          m.stages.size() == 2 && m.stages[0].elemLoads.size() == 1
          && m.stages[0].elemLoads[0].e1 == 1 && m.stages[0].elemLoads[0].e2 == 1
          && m.stages[0].elemLoads[0].dir == "GZ"
          && std::abs(m.stages[0].elemLoads[0].q1 + q) < 1e-12
          && std::abs(m.stages[0].elemLoads[0].q2 + q) < 1e-12
          && m.stages[1].unloadElems.size() == 1
          && m.stages[1].unloadElems[0] == 1 ? 1.0 : 0.0, 1.0, 0.0);

    Model3D ms;
    ms.nodes[1] = Vec3(0.0, 0.0, 0.0);
    ms.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = E; e.A = A; e.Iy = I; e.Iz = I; e.J = 0.1; e.G = 1.25e10;
    ms.elements = {e};
    for (int d = 1; d <= 6; ++d) ms.constraints.push_back({1, d, 0.0, 0.0});
    ms.elemLoads.push_back({1, 1, "GZ", -q, -q});
    const auto Ustatic = solveModel3D(ms);
    const int tip = buildDofMap3D(ms).safeDof(2, 2);
    const double uStatic = Ustatic[static_cast<std::size_t>(tip)];
    const double uExact = -q * L * L * L * L / (8.0 * E * I);
    const auto rs = solveModel3DStages(m);
    const int tipS = rs[0].dm.safeDof(2, 2);
    const double uStage = tipS >= 0 ? rs[0].U[tipS] : 0.0;
    check("3D 线性阶段单元分布荷载与直接静力/悬臂闭式解一致",
          std::abs(uStage - uStatic) < 1e-12 * std::max(1.0, std::abs(uExact))
          && std::abs(uStage - uExact) < 1e-12 * std::max(1.0, std::abs(uExact)) ? 1.0 : 0.0,
          1.0, 0.0);

    // 阶段杆端内力回算必须携带本阶段分布荷载增量并扣除固端力，
    // 与同一分布荷载的直接静力杆端内力逐分量一致（第 94 批修复）。
    const DofMap3D dmStatic = buildDofMap3D(ms);
    const Eigen::VectorXd flStatic =
        beam3DLocalEndForces(ms, dmStatic, ms.elements[0], Ustatic);
    const BeamEndForces expEnd1 = beamEndForcesAt(flStatic, 12, 1);
    const BeamEndForces expEnd2 = beamEndForcesAt(flStatic, 12, 2);
    Model3D mOne = m;
    mOne.stages.pop_back();   // 仅保留受载阶段 1，无卸荷
    const auto rsOne = solveModel3DStages(mOne);
    const auto finOne = compute3DFinalStageBeamForces(mOne, rsOne);
    auto sameForce = [](const BeamEndForces3D& a, const BeamEndForces& b) {
        const double vals[6][2] = {{a.N, b.N}, {a.Vy, b.Vy}, {a.Vz, b.Vz},
                                   {a.T, b.T}, {a.My, b.My}, {a.Mz, b.Mz}};
        for (const auto& p : vals)
            if (std::abs(p[0] - p[1]) > 1e-8 * std::max(1.0, std::abs(p[1])))
                return false;
        return true;
    };
    bool stageForceOk = finOne.size() == 2;
    for (const auto& f : finOne) {
        if (f.elem != 1) { stageForceOk = false; continue; }
        stageForceOk = stageForceOk &&
            sameForce(f, f.end == 1 ? expEnd1 : expEnd2);
    }
    check("3D 线性阶段单元分布荷载成桥杆端内力扣固端力与静力一致",
          stageForceOk && std::abs(expEnd1.Vz) > 1.0 ? 1.0 : 0.0, 1.0, 0.0);

    double finalUz = 1e9;
    for (const auto& dsp : compute3DFinalStageDisplacement(m, rs))
        if (dsp.node == 2 && dsp.dof == 3) finalUz = dsp.maxVal;
    double finalForce = 0.0;
    for (const auto& f : compute3DFinalStageBeamForces(m, rs))
        finalForce = std::max({finalForce, std::abs(f.N), std::abs(f.Vy),
                               std::abs(f.Vz), std::abs(f.T), std::abs(f.My),
                               std::abs(f.Mz)});
    check("3D 线性阶段按单元卸荷：末态位移与成桥内力回零",
          std::abs(finalUz) < 1e-12 && finalForce < 1e-6 ? 1.0 : 0.0, 1.0, 0.0);

    const auto rb = solveModel3DStagesBackward(m);
    const int dbr0 = rb[0].dm.safeDof(2, 2);
    const int dbr1 = rb[1].dm.safeDof(2, 2);
    const double ubFinal = dbr0 >= 0 ? rb[0].U[dbr0] : 1e9;
    const double ubFirst = dbr1 >= 0 ? rb[1].U[dbr1] : 0.0;
    check("3D 倒拆消费阶段单元分布荷载与按单元卸荷快照",
          rb.size() == 2 && rb[0].stage == 2 && rb[1].stage == 1
          && std::abs(ubFinal) < 1e-12
          && std::abs(ubFirst - uStatic) < 1e-12 ? 1.0 : 0.0, 1.0, 0.0);

    Model3D mKeep = m;
    mKeep.stages[1].unloadElems.clear();
    check("3D 屈曲参考荷载消费阶段单元分布荷载与卸荷",
          finalStageBucklingModel3D(m).elemLoads.empty()
          && finalStageBucklingModel3D(mKeep).elemLoads.size() == 1 ? 1.0 : 0.0,
          1.0, 0.0);

    Model3D mReload = m;
    mReload.stages[1].elemLoads.push_back({1, 1, "GZ", -4000.0, -4000.0});
    const auto rsReload = solveModel3DStages(mReload);
    double reloadUz = 1e9;
    for (const auto& dsp : compute3DFinalStageDisplacement(mReload, rsReload))
        if (dsp.node == 2 && dsp.dof == 3) reloadUz = dsp.maxVal;
    check("3D 同阶段先按单元卸荷再加载：最终累计等于 0.4 倍原始分布荷载",
          std::abs(reloadUz - 0.4 * uExact) < 1e-12 ? 1.0 : 0.0, 1.0, 0.0);

    auto rejects = [&](const std::string& tag, const std::string& tail) {
        const auto p = writeModel(tag, tail);
        bool threw = false;
        try { (void)readModel3D(p.string()); }
        catch (const std::exception&) { threw = true; }
        std::error_code ec; std::filesystem::remove(p, ec);
        return threw;
    };
    check("3D *STAGE_ELEMENT_LOAD 拒绝坏阶段/坏单元/坏方向/缺字段/非有限值",
          rejects("badstage", "*STAGE\n1 ACTIVE=1\n2\n*STAGE_ELEMENT_LOAD\n9 ELEM=1 DIR=GZ Q1=-1 Q2=-1")
          && rejects("badelem", "*STAGE\n1 ACTIVE=1\n2\n*STAGE_ELEMENT_LOAD\n1 ELEM=999 DIR=GZ Q1=-1 Q2=-1")
          && rejects("baddir", "*STAGE\n1 ACTIVE=1\n2\n*STAGE_ELEMENT_LOAD\n1 ELEM=1 DIR=XX Q1=-1 Q2=-1")
          && rejects("missing", "*STAGE\n1 ACTIVE=1\n2\n*STAGE_ELEMENT_LOAD\n1 ELEM=1 DIR=GZ Q1=-1")
          && rejects("nan", "*STAGE\n1 ACTIVE=1\n2\n*STAGE_ELEMENT_LOAD\n1 ELEM=1 DIR=GZ Q1=nan Q2=-1") ? 1.0 : 0.0,
          1.0, 0.0);
    check("3D *STAGE_UNLOAD ELEM= 拒绝混写/重复/不存在单元",
          rejects("mix", baseStage + "*STAGE_UNLOAD\n2 ELEM=1 NODE=2 DOF=3")
          && rejects("dup", baseStage + "*STAGE_UNLOAD\n2 ELEM=1\n2 ELEM=1")
          && rejects("missing2", baseStage + "*STAGE_UNLOAD\n2 ELEM=999") ? 1.0 : 0.0,
          1.0, 0.0);
    std::error_code ec;
    std::filesystem::remove(p_ok, ec);
}

void test3DStageGravity() {
    std::printf("\n[3D-12d] 施工阶段重力/自重（*STAGE_GRAVITY / *STAGE_SELF_WEIGHT）\n");
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path();
    const double L = 10.0, E = 3.0e10, A = 0.25, I = 1.0, dens = 2500.0;
    const double gmag = 9.81, w = dens * A * gmag;
    const std::string head =
        "*NODE\n1 0 0 0\n2 10 0 0\n3 20 0 0\n"
        "*ET\n1 BEAM\n*MP\n1 E=3e10 DENS=2500\n"
        "*R\n1 A=0.25 IY=1 IZ=1 J=0.1 G=1.25e10\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
        "*BOUNDARY\n1 1-6 0\n";
    auto writeModel = [&](const std::string& tag, const std::string& tail) {
        const auto p = dir / ("stage_gravity_" + tag + "_" + std::to_string(stamp) + ".dat");
        { std::ofstream out(p); out << head << tail << "\n*END\n"; }
        return p;
    };
    const std::string stages2 = "*STAGE\n1 ACTIVE=1\n2 ACTIVE=2\n";
    const auto p_ok = writeModel("ok", stages2 +
        "*STAGE_GRAVITY\n1 GX=0 GY=0 GZ=-9.81\n"
        "*STAGE_SELF_WEIGHT\n2 ELEM=1 RULE=MASS VALUE=1000\n");
    Model3D mFile = readModel3D(p_ok.string());
    check("3D *STAGE_GRAVITY / *STAGE_SELF_WEIGHT 解析",
          mFile.stages.size() == 2
          && mFile.stages[0].hasGravity
          && std::abs(mFile.stages[0].gravity.z() + gmag) < 1e-12
          && mFile.stages[1].selfWeights.size() == 1
          && mFile.stages[1].selfWeights[0].elem == 1
          && mFile.stages[1].selfWeights[0].rule == "MASS"
          && std::abs(mFile.stages[1].selfWeights[0].value - 1000.0) < 1e-12
          ? 1.0 : 0.0, 1.0, 0.0);

    auto sameForce = [](const BeamEndForces3D& a, const BeamEndForces& b) {
        const double vals[6][2] = {{a.N, b.N}, {a.Vy, b.Vy}, {a.Vz, b.Vz},
                                   {a.T, b.T}, {a.My, b.My}, {a.Mz, b.Mz}};
        for (const auto& p : vals)
            if (std::abs(p[0] - p[1]) > 1e-8 * std::max(1.0, std::abs(p[1])))
                return false;
        return true;
    };
    auto maxDiff = [](const std::vector<double>& a, const std::vector<double>& b) {
        if (a.size() != b.size()) return 1e300;
        double d = 0.0;
        for (std::size_t i = 0; i < a.size(); ++i) d = std::max(d, std::abs(a[i] - b[i]));
        return d;
    };
    auto maxAbs = [](const std::vector<double>& a) {
        double d = 0.0;
        for (double v : a) d = std::max(d, std::abs(v));
        return d;
    };

    // ---- 单阶段闭式解 / 静力对拍，以及成桥杆端内力扣固端力 ----
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e; e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = E; e.A = A; e.Iy = I; e.Iz = I; e.J = 0.1; e.G = 1.25e10; e.dens = dens;
    m.elements = {e};
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    Model3D::Stage3D st1; st1.id = 1; st1.activate = {1};
    st1.hasGravity = true; st1.gravity = Vec3(0.0, 0.0, -gmag);
    m.stages = {st1};
    Model3D ms = m; ms.stages.clear(); ms.g = Vec3(0.0, 0.0, -gmag);
    const auto Ustat = solveModel3D(ms);
    const auto rstat = solveModel3DStages(m);
    const double uExact = -w * L * L * L * L / (8.0 * E * I);
    const int tipDof = rstat[0].dm.safeDof(2, 2);
    const double uStage = tipDof >= 0 ? rstat[0].U[tipDof] : 0.0;
    check("3D 阶段自动密度自重与直接静力/悬臂闭式解一致",
          maxDiff(rstat[0].U, Ustat) <= 1e-12 * std::max(1.0, maxAbs(Ustat))
          && std::abs(uStage - uExact) <= 1e-12 * std::max(1.0, std::abs(uExact))
          ? 1.0 : 0.0, 1.0, 0.0);

    const DofMap3D dmStat = buildDofMap3D(ms);
    const Eigen::VectorXd flStat = beam3DLocalEndForces(ms, dmStat, ms.elements[0], Ustat);
    const BeamEndForces exp1 = beamEndForcesAt(flStat, 12, 1);
    const BeamEndForces exp2 = beamEndForcesAt(flStat, 12, 2);
    bool forceOk = std::abs(exp1.Vz - w * L) < 1e-6
                   && std::abs(exp1.My - w * L * L / 2.0) < 1e-6;
    const auto finStat = compute3DFinalStageBeamForces(m, rstat);
    forceOk = forceOk && finStat.size() == 2;
    for (const auto& f : finStat) {
        if (f.elem != 1) { forceOk = false; continue; }
        forceOk = forceOk && sameForce(f, f.end == 1 ? exp1 : exp2);
    }
    check("3D 阶段自重成桥杆端内力扣固端力与静力/闭式一致",
          forceOk ? 1.0 : 0.0, 1.0, 0.0);

    // 任意方向重力：与顶层 *GRAVITY 直接静力逐自由度一致
    const Vec3 gInc(1.5, -0.4, -9.81);
    Model3D mInc = m;
    mInc.stages[0].gravity = gInc;
    Model3D msInc = ms;
    msInc.g = gInc;
    const auto rInc = solveModel3DStages(mInc);
    const auto Uinc = solveModel3D(msInc);
    check("3D 阶段任意方向重力与顶层 *GRAVITY 静力一致",
          maxDiff(rInc[0].U, Uinc) <= 1e-12 * std::max(1.0, maxAbs(Uinc))
          ? 1.0 : 0.0, 1.0, 0.0);

    // ---- 两阶段：重力场延续，自动自重每个单元只计一次 ----
    Model3D m2;
    m2.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m2.nodes[2] = Vec3(L, 0.0, 0.0);
    m2.nodes[3] = Vec3(2.0 * L, 0.0, 0.0);
    Element3D e1 = e; e1.id = 1; e1.n1 = 1; e1.n2 = 2;
    Element3D e2 = e; e2.id = 2; e2.n1 = 2; e2.n2 = 3;
    m2.elements = {e1, e2};
    for (int d = 1; d <= 6; ++d) m2.constraints.push_back({1, d, 0.0});
    Model3D::Stage3D s21; s21.id = 1; s21.activate = {1};
    s21.hasGravity = true; s21.gravity = Vec3(0.0, 0.0, -gmag);
    Model3D::Stage3D s22; s22.id = 2; s22.activate = {2};
    m2.stages = {s21, s22};
    const auto r2 = solveModel3DStages(m2);

    Model3D ctrl2;
    ctrl2.nodes = m2.nodes;
    Element3D e1n = e1; e1n.dens = 0.0;
    Element3D e2n = e2; e2n.dens = dens;
    ctrl2.elements = {e1n, e2n};
    ctrl2.constraints = m2.constraints;
    ctrl2.g = Vec3(0.0, 0.0, -gmag);
    const auto Uctrl2 = solveModel3D(ctrl2);
    bool stage1Match = true;
    for (int k = 0; k < 6; ++k) {
        const int d1 = r2[0].dm.safeDof(2, k), d0 = dmStat.safeDof(2, k);
        if (d1 < 0 || d0 < 0 || std::abs(r2[0].U[d1] - Ustat[d0]) > 1e-12)
            stage1Match = false;
    }
    check("3D 阶段重力延续：阶段1仅计本阶段单元、阶段2只计新激活单元",
          stage1Match
          && maxDiff(r2[1].U, Uctrl2) <= 1e-12 * std::max(1.0, maxAbs(Uctrl2))
          ? 1.0 : 0.0, 1.0, 0.0);

    Model3D m2same = m2;
    m2same.stages[1].hasGravity = true;
    m2same.stages[1].gravity = Vec3(0.0, 0.0, -gmag);
    const auto r2same = solveModel3DStages(m2same);
    check("3D 阶段重复声明同一重力不重复计重",
          maxDiff(r2same[1].U, r2[1].U) <= 1e-12
          ? 1.0 : 0.0, 1.0, 0.0);

    // 显式 *STAGE_SELF_WEIGHT 为本阶段增量，即使单元已计过自动自重仍叠加。
    Model3D m2sw = m2;
    Model3D::SelfWeight3D sw;
    sw.all = false; sw.elem = 1; sw.rule = "MASS"; sw.value = 1000.0;
    m2sw.stages[1].selfWeights.push_back(sw);
    const auto r2sw = solveModel3DStages(m2sw);
    Model3D ctrlSw;
    ctrlSw.nodes = m2.nodes;
    Element3D e1z = e1; e1z.dens = 0.0;
    Element3D e2z = e2; e2z.dens = 0.0;
    ctrlSw.elements = {e1z, e2z};
    ctrlSw.constraints = m2.constraints;
    ctrlSw.elemLoads.push_back({1, 1, "GZ", -1000.0 * gmag, -1000.0 * gmag});
    const auto UctrlSw = solveModel3D(ctrlSw);
    std::vector<double> dInc(r2sw[1].U.size(), 0.0);
    for (std::size_t i = 0; i < dInc.size() && i < r2[1].U.size(); ++i)
        dInc[i] = r2sw[1].U[i] - r2[1].U[i];
    check("3D *STAGE_SELF_WEIGHT 显式自重按阶段增量叠加",
          maxDiff(dInc, UctrlSw) <= 1e-10 * std::max(1.0, maxAbs(UctrlSw))
          ? 1.0 : 0.0, 1.0, 0.0);

    // ---- 线性倒拆与屈曲参考荷载 ----
    Model3D fullStatic;
    fullStatic.nodes = m2.nodes;
    fullStatic.elements = {e1, e2};
    fullStatic.constraints = m2.constraints;
    fullStatic.g = Vec3(0.0, 0.0, -gmag);
    const auto Ufull = solveModel3D(fullStatic);
    const auto rb2 = solveModel3DStagesBackward(m2);
    bool backStage1 = true;
    for (int k = 0; k < 6; ++k) {
        const int d1 = rb2[1].dm.safeDof(2, k), d0 = dmStat.safeDof(2, k);
        if (d1 < 0 || d0 < 0 || std::abs(rb2[1].U[d1] - Ustat[d0]) > 1e-12)
            backStage1 = false;
    }
    check("3D 倒拆消费阶段重力/自重累计快照",
          rb2.size() == 2 && rb2[0].stage == 2 && rb2[1].stage == 1
          && maxDiff(rb2[0].U, Ufull) <= 1e-12 * std::max(1.0, maxAbs(Ufull))
          && backStage1 ? 1.0 : 0.0, 1.0, 0.0);

    const Model3D refG = finalStageBucklingModel3D(m2);
    bool refOk = refG.gravityLoads.size() == 2 && refG.elemLoads.empty();
    double refSum = 0.0;
    for (const auto& gl : refG.gravityLoads) {
        refOk = refOk && gl.q > 0.0 && gl.dir.z() < -0.9999;
        refSum += gl.q;
    }
    const auto UrefG = solveModel3D(refG);
    check("3D 屈曲参考荷载消费阶段重力/自重累计",
          refOk && std::abs(refSum - 2.0 * w) < 1e-9
          && maxDiff(UrefG, Ufull) <= 1e-12 * std::max(1.0, maxAbs(Ufull))
          ? 1.0 : 0.0, 1.0, 0.0);

    // ---- 默认零污染 / 拒绝非法输入 ----
    Model3D mNoG = m;
    mNoG.stages[0].hasGravity = false;
    mNoG.stages[0].selfWeights.push_back(sw);
    bool noGravityThrew = false;
    try { (void)solveModel3DStages(mNoG); }
    catch (const std::exception&) { noGravityThrew = true; }
    Model3D mB7 = m;
    mB7.elements[0].type = "BEAM7";
    mB7.elements[0].Iw = 0.01;
    bool beam7Threw = false;
    try { (void)solveModel3DStages(mB7); }
    catch (const std::exception&) { beam7Threw = true; }
    check("3D 阶段自重无重力拒绝 / BEAM7 显式拒绝",
          noGravityThrew && beam7Threw ? 1.0 : 0.0, 1.0, 0.0);

    auto rejects = [&](const std::string& tag, const std::string& tail) {
        const auto p = writeModel(tag, tail);
        bool threw = false;
        try { (void)readModel3D(p.string()); }
        catch (const std::exception&) { threw = true; }
        std::error_code ec; std::filesystem::remove(p, ec);
        return threw;
    };
    const std::string g1 = stages2 + "*STAGE_GRAVITY\n1 GX=0 GY=0 GZ=-9.81\n";
    check("3D *STAGE_GRAVITY 拒绝坏阶段/重复/缺分量/非有限/未知字段",
          rejects("gstage", stages2 + "*STAGE_GRAVITY\n9 GX=0 GY=0 GZ=-9.81")
          && rejects("gdup", g1 + "*STAGE_GRAVITY\n1 GX=0 GY=0 GZ=-9.81")
          && rejects("gmiss", stages2 + "*STAGE_GRAVITY\n1 GX=0 GY=0")
          && rejects("gnan", stages2 + "*STAGE_GRAVITY\n1 GX=0 GY=0 GZ=nan")
          && rejects("gunk", stages2 + "*STAGE_GRAVITY\n1 GX=0 GY=0 GZ=-9.81 XX=1")
          ? 1.0 : 0.0, 1.0, 0.0);
    check("3D *STAGE_SELF_WEIGHT 拒绝无重力/坏规则/坏阶段/坏单元/未激活/重复/非有限",
          rejects("swnog", stages2 + "*STAGE_SELF_WEIGHT\n1 ELEM=ALL RULE=RHO VALUE=2500")
          && rejects("swrule", g1 + "*STAGE_SELF_WEIGHT\n1 ELEM=ALL RULE=WEIGHT VALUE=1")
          && rejects("swstage", g1 + "*STAGE_SELF_WEIGHT\n9 ELEM=ALL RULE=RHO VALUE=1")
          && rejects("swmiss", g1 + "*STAGE_SELF_WEIGHT\n1 ELEM=999 RULE=RHO VALUE=1")
          && rejects("swinact", g1 + "*STAGE_SELF_WEIGHT\n1 ELEM=2 RULE=RHO VALUE=1")
          && rejects("swdup", g1 + "*STAGE_SELF_WEIGHT\n1 ELEM=1,1 RULE=RHO VALUE=1")
          && rejects("swnan", g1 + "*STAGE_SELF_WEIGHT\n1 ELEM=ALL RULE=RHO VALUE=nan")
          ? 1.0 : 0.0, 1.0, 0.0);
    std::error_code ec;
    std::filesystem::remove(p_ok, ec);
}

void test3DStageTemperature() {
    std::printf("\n[3D-12e] 施工阶段均匀/线性温度（*STAGE_TEMPERATURE / *STAGE_ELEMENT_TEMPERATURE）\n");
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path();
    const double L = 10.0, E = 3.0e10, A = 0.25, I = 1.0, alpha = 1.0e-5, H = 2.0;
    const std::string head =
        "*NODE\n1 0 0 0\n2 10 0 0\n"
        "*ET\n1 BEAM\n*MP\n1 E=3e10 DENS=0\n"
        "*R\n1 A=0.25 IY=1 IZ=1 J=0.1 G=1.25e10 ALPHA=1e-5 H=2\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
        "*BOUNDARY\n1 1-6 0\n2 1-6 0\n";
    auto writeModel = [&](const std::string& tag, const std::string& tail) {
        const auto p = dir / ("stage_temperature_" + tag + "_" + std::to_string(stamp) + ".dat");
        { std::ofstream out(p); out << head << tail << "\n*END\n"; }
        return p;
    };
    const auto p_ok = writeModel("ok",
        "*STAGE\n1 ACTIVE=1\n"
        "*STAGE_TEMPERATURE\n1 DT=15\n"
        "*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=1 KIND=GRADIENT DT=10\n");
    Model3D mFile = readModel3D(p_ok.string());
    check("3D *STAGE_TEMPERATURE / *STAGE_ELEMENT_TEMPERATURE 解析",
          mFile.stages.size() == 1
          && mFile.stages[0].hasUniformTemp
          && std::abs(mFile.stages[0].uniformTemp - 15.0) < 1e-12
          && mFile.stages[0].elemTemps.size() == 1
          && mFile.stages[0].elemTemps[0].elem == 1
          && mFile.stages[0].elemTemps[0].kind == "GRADIENT"
          && std::abs(mFile.stages[0].elemTemps[0].dT - 10.0) < 1e-12
          ? 1.0 : 0.0, 1.0, 0.0);

    auto makeBeam = [&](bool cantilever) {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(L, 0.0, 0.0);
        Element3D e; e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
        e.E = E; e.A = A; e.Iy = I; e.Iz = I; e.J = 0.1; e.G = 1.25e10;
        e.alpha = alpha; e.h = H;
        m.elements = {e};
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
        if (!cantilever)
            for (int d = 1; d <= 6; ++d) m.constraints.push_back({2, d, 0.0});
        return m;
    };

    // 固端梁均匀升温：轴压 N=E·A·α·ΔT，阶段与直接静力/闭式一致。
    Model3D ms = makeBeam(false);
    ms.uniformTemp = 15.0;
    const auto Us = solveModel3D(ms);
    const DofMap3D dms = buildDofMap3D(ms);
    const BeamEndForces fs =
        beamEndForcesAt(beam3DLocalEndForces(ms, dms, ms.elements[0], Us), 12, 1);
    const double N_theory = E * A * alpha * 15.0;
    Model3D msu = makeBeam(false);
    Model3D::Stage3D sU; sU.id = 1; sU.activate = {1};
    sU.hasUniformTemp = true; sU.uniformTemp = 15.0;
    msu.stages = {sU};
    const auto rsu = solveModel3DStages(msu);
    double nStageU = 0.0;
    for (const auto& f : compute3DFinalStageBeamForces(msu, rsu))
        if (f.elem == 1 && f.end == 1) nStageU = f.N;
    check("3D 阶段均匀温度轴压 = -E·A·α·ΔT 且与静力杆端力一致",
          std::abs(std::abs(fs.N) - N_theory) < 1e-6 * N_theory
          && std::abs(nStageU - fs.N) < 1e-6 * std::max(1.0, std::abs(fs.N))
          ? 1.0 : 0.0, 1.0, 0.0);

    // 固端梁梯度升温：固端弯矩 M=E·I·α·ΔT/H，阶段回扣热固端力。
    Model3D mg = makeBeam(false);
    mg.elemTemps.push_back({1, "GRADIENT", 10.0});
    const auto Ug = solveModel3D(mg);
    const DofMap3D dmg = buildDofMap3D(mg);
    const BeamEndForces fg =
        beamEndForcesAt(beam3DLocalEndForces(mg, dmg, mg.elements[0], Ug), 12, 1);
    const double M_theory = E * I * alpha * 10.0 / H;
    Model3D mgs = makeBeam(false);
    Model3D::Stage3D sG; sG.id = 1; sG.activate = {1};
    sG.elemTemps.push_back({1, "GRADIENT", 10.0});
    mgs.stages = {sG};
    const auto rsg = solveModel3DStages(mgs);
    double myStageG = 0.0;
    for (const auto& f : compute3DFinalStageBeamForces(mgs, rsg))
        if (f.elem == 1 && f.end == 1) myStageG = f.My;
    check("3D 阶段梯度温度弯矩 = E·I·α·ΔT/H 且与静力杆端力一致",
          std::abs(std::abs(fg.My) - M_theory) < 1e-6 * M_theory
          && std::abs(myStageG - fg.My) < 1e-6 * std::max(1.0, std::abs(fg.My))
          ? 1.0 : 0.0, 1.0, 0.0);

    // 悬臂均匀温度自由膨胀 + 后续阶段反向温度增量（阶段增量口径）。
    const double uFree = alpha * 15.0 * L;
    Model3D mc = makeBeam(true);
    Model3D::Stage3D c1; c1.id = 1; c1.activate = {1};
    c1.hasUniformTemp = true; c1.uniformTemp = 15.0;
    Model3D::Stage3D c2; c2.id = 2;
    c2.elemTemps.push_back({1, "UNIFORM", -5.0});
    mc.stages = {c1, c2};
    const auto rmc = solveModel3DStages(mc);
    const int tx = rmc[0].dm.safeDof(2, 0);
    const int tx2 = rmc[1].dm.safeDof(2, 0);
    const double u1 = tx >= 0 ? rmc[0].U[tx] : 0.0;
    const double u2 = tx2 >= 0 ? rmc[1].U[tx2] : 0.0;
    Model3D mcStatic = makeBeam(true);
    mcStatic.elemTemps.push_back({1, "UNIFORM", -5.0});
    const auto UcStatic = solveModel3D(mcStatic);
    double maxIncDiff = 0.0;
    for (int d = 0; d < static_cast<int>(rmc[1].U.size()) && d < static_cast<int>(UcStatic.size()); ++d)
        maxIncDiff = std::max(maxIncDiff, std::abs(rmc[1].U[d] - UcStatic[d]));
    check("3D 阶段均匀温度为增量：悬臂自由膨胀 u=αΔT·L，后阶段 -5℃ 增量与静力一致",
          std::abs(u1 - uFree) < 1e-12
          && std::abs((u1 + u2) - alpha * 10.0 * L) < 1e-12
          && maxIncDiff < 1e-12 ? 1.0 : 0.0, 1.0, 0.0);

    // 悬臂梯度自由弯曲：阶段位移与直接静力一致，自由端无热固端力。
    Model3D mgc = makeBeam(true);
    mgc.elemTemps.push_back({1, "GRADIENT", 10.0});
    const auto Ugc = solveModel3D(mgc);
    Model3D mgcs = makeBeam(true);
    Model3D::Stage3D scg; scg.id = 1; scg.activate = {1};
    scg.elemTemps.push_back({1, "GRADIENT", 10.0});
    mgcs.stages = {scg};
    const auto rmgc = solveModel3DStages(mgcs);
    double maxDispDiff = 0.0;
    for (int d = 0; d < static_cast<int>(rmgc[0].U.size()) && d < static_cast<int>(Ugc.size()); ++d)
        maxDispDiff = std::max(maxDispDiff, std::abs(rmgc[0].U[d] - Ugc[d]));
    double maxFreeForce = 0.0;
    for (const auto& f : compute3DFinalStageBeamForces(mgcs, rmgc))
        maxFreeForce = std::max({maxFreeForce, std::abs(f.N), std::abs(f.Vz), std::abs(f.My)});
    check("3D 阶段梯度温度悬臂自由弯曲位移与静力一致、杆端力≈0",
          maxDispDiff < 1e-12 && maxFreeForce < 1e-6 ? 1.0 : 0.0, 1.0, 0.0);

    // 自由 TRUSS 均匀升温：compute3DStageEnvelope 不得输出虚假热轴力。
    Model3D mt;
    mt.nodes[1] = Vec3(0.0, 0.0, 0.0);
    mt.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D te; te.id = 1; te.type = "TRUSS"; te.n1 = 1; te.n2 = 2;
    te.E = E; te.A = A; te.alpha = alpha;
    mt.elements = {te};
    for (int d = 1; d <= 3; ++d) mt.constraints.push_back({1, d, 0.0});
    mt.constraints.push_back({2, 2, 0.0});
    mt.constraints.push_back({2, 3, 0.0});
    Model3D::Stage3D st; st.id = 1; st.activate = {1};
    st.hasUniformTemp = true; st.uniformTemp = 10.0;
    mt.stages = {st};
    const auto rmt = solveModel3DStages(mt);
    const auto envT = compute3DStageEnvelope(mt, rmt);
    double maxNTruss = 0.0;
    for (const auto& row : envT)
        maxNTruss = std::max({maxNTruss, std::abs(row.Nmin), std::abs(row.Nmax)});
    check("3D 阶段自由 TRUSS 均匀升温轴力≈0（包络扣热应变）",
          maxNTruss < 1e-6 ? 1.0 : 0.0, 1.0, 0.0);

    // 线性倒拆对阶段温度显式拒绝。
    bool backU = false, backG = false;
    try { (void)solveModel3DStagesBackward(msu); }
    catch (const std::exception& err) {
        backU = std::string(err.what()).find("STAGE_TEMPERATURE") != std::string::npos;
    }
    try { (void)solveModel3DStagesBackward(mgs); }
    catch (const std::exception&) { backG = true; }
    check("3D 线性倒拆显式拒绝阶段均匀/逐单元温度",
          backU && backG ? 1.0 : 0.0, 1.0, 0.0);

    // 非 BEAM 梯度温度与 BEAM7 均匀温度显式拒绝。
    Model3D mtruss = mt;
    mtruss.stages[0].hasUniformTemp = false;
    mtruss.stages[0].elemTemps.push_back({1, "GRADIENT", 5.0});
    bool gradTrussThrew = false;
    try { (void)solveModel3DStages(mtruss); }
    catch (const std::exception&) { gradTrussThrew = true; }
    Model3D mb7 = makeBeam(false);
    mb7.elements[0].type = "BEAM7"; mb7.elements[0].Iw = 0.01;
    Model3D::Stage3D sb7; sb7.id = 1; sb7.activate = {1};
    sb7.hasUniformTemp = true; sb7.uniformTemp = 10.0;
    mb7.stages = {sb7};
    bool b7Threw = false;
    try { (void)solveModel3DStages(mb7); }
    catch (const std::exception&) { b7Threw = true; }
    check("3D 阶段温度拒绝非 BEAM 梯度与 BEAM7 均匀升温",
          gradTrussThrew && b7Threw ? 1.0 : 0.0, 1.0, 0.0);

    auto rejects = [&](const std::string& tag, const std::string& tail) {
        const auto p = writeModel(tag, tail);
        bool threw = false;
        try { (void)readModel3D(p.string()); }
        catch (const std::exception&) { threw = true; }
        std::error_code ec; std::filesystem::remove(p, ec);
        return threw;
    };
    check("3D *STAGE_TEMPERATURE 拒绝坏阶段/重复/缺 DT/非有限/未知字段",
          rejects("ustage", "*STAGE\n1 ACTIVE=1\n*STAGE_TEMPERATURE\n9 DT=15")
          && rejects("udup", "*STAGE\n1 ACTIVE=1\n*STAGE_TEMPERATURE\n1 DT=15\n1 DT=20")
          && rejects("umiss", "*STAGE\n1 ACTIVE=1\n*STAGE_TEMPERATURE\n1")
          && rejects("unan", "*STAGE\n1 ACTIVE=1\n*STAGE_TEMPERATURE\n1 DT=nan")
          && rejects("uunk", "*STAGE\n1 ACTIVE=1\n*STAGE_TEMPERATURE\n1 DT=15 XX=1")
          ? 1.0 : 0.0, 1.0, 0.0);
    check("3D *STAGE_ELEMENT_TEMPERATURE 拒绝坏阶段/缺字段/坏 KIND/ALL/重复/非有限/不存在",
          rejects("estage", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n9 ELEM=1 KIND=UNIFORM DT=1")
          && rejects("emiss", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=1 KIND=UNIFORM")
          && rejects("ekind", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=1 KIND=XX DT=1")
          && rejects("eall", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=ALL KIND=UNIFORM DT=1")
          && rejects("edup", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=1,1 KIND=UNIFORM DT=1")
          && rejects("enan", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=1 KIND=UNIFORM DT=nan")
          && rejects("emiss2", "*STAGE\n1 ACTIVE=1\n*STAGE_ELEMENT_TEMPERATURE\n1 ELEM=999 KIND=UNIFORM DT=1")
          ? 1.0 : 0.0, 1.0, 0.0);
    std::error_code ec;
    std::filesystem::remove(p_ok, ec);
}

void test3DNonStageStaticFallback() {
    std::printf("\n[3D-12f] 无 *STAGE 非阶段静力经阶段入口的单阶段回退\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(10.0, 0.0, 0.0);
    Element3D e; e.id = 1; e.type = "BEAM"; e.n1 = 1; e.n2 = 2;
    e.E = 3.0e10; e.A = 0.25; e.Iy = 1.0; e.Iz = 1.0;
    e.J = 0.1; e.G = 1.25e10; e.dens = 2500.0;
    e.alpha = 1.0e-5; e.h = 2.0;
    m.elements = {e};
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    // 顶层所有非阶段静力通道一起打开：集中力 + 单元分布荷载 + 自动重力 +
    // 均匀/梯度温度；m.stages 保持为空。
    m.loads.push_back({2, 3, -5000.0});
    m.elemLoads.push_back({1, 1, "GZ", -1000.0, -1000.0});
    m.g = Vec3(0.0, 0.0, -9.81);
    Model3D::SelfWeight3D sw;
    sw.all = true; sw.rule = "MASS"; sw.value = 100.0;
    m.selfWeights.push_back(sw);
    m.uniformTemp = 10.0;
    m.elemTemps.push_back({1, "GRADIENT", 5.0});
    Model3D::TempProfile3D tp;
    tp.all = true; tp.T1 = 14.0; tp.T2 = 5.5;
    tp.A = 0.10; tp.B = 0.30; tp.H = 2.0;
    m.tempProfiles.push_back(tp);
    Model3D::Lane3D lane;
    lane.nodes = {1, 2}; lane.q = -1000.0; lane.p = -10000.0;
    lane.dof = 3; lane.reduction = 1.0; lane.impact = 1.0;
    m.lanes.push_back(lane);

    const auto U = solveModel3D(m);
    const DofMap3D dm = buildDofMap3D(m);
    const Eigen::VectorXd fl = beam3DLocalEndForces(m, dm, e, U);
    const BeamEndForces f1 = beamEndForcesAt(fl, 12, 1);
    const BeamEndForces f2 = beamEndForcesAt(fl, 12, 2);
    const auto rs = solveModel3DStages(m);
    double maxUdiff = 0.0;
    if (rs.size() == 1 && rs[0].U.size() == U.size())
        for (std::size_t i = 0; i < U.size(); ++i)
            maxUdiff = std::max(maxUdiff, std::abs(rs[0].U[i] - U[i]));
    check("3D 无 *STAGE 经 solveModel3DStages 返回 staticFallback 单阶段且 U 与静力一致",
          rs.size() == 1 && rs[0].stage == 1 && rs[0].staticFallback
          && rs[0].hasActiveElems && rs[0].activeElems.size() == 1
          && rs[0].activeElems[0] == 1
          && rs[0].U.size() == U.size()
          && maxUdiff <= 1e-14 ? 1.0 : 0.0, 1.0, 0.0);

    bool forceOk = true;
    const auto fin = compute3DFinalStageBeamForces(m, rs);
    forceOk = forceOk && fin.size() == 2;
    for (const auto& f : fin) {
        const BeamEndForces& exp = (f.end == 1) ? f1 : f2;
        forceOk = forceOk && std::abs(f.N - exp.N) < 1e-8 * std::max(1.0, std::abs(exp.N))
               && std::abs(f.Vz - exp.Vz) < 1e-8 * std::max(1.0, std::abs(exp.Vz))
               && std::abs(f.My - exp.My) < 1e-8 * std::max(1.0, std::abs(exp.My));
    }
    check("3D 非阶段静力回退的成桥杆端力扣顶层荷载/重力/温度与静力一致",
          forceOk ? 1.0 : 0.0, 1.0, 0.0);

    const auto envN = compute3DStageEnvelope(m, rs);
    const auto envB = compute3DBeamEnvelope(m, rs);
    bool envOk = envN.size() == 1 && envB.size() == 1
              && std::abs(envN[0].Nmin - f1.N) < 1e-8 * std::max(1.0, std::abs(f1.N))
              && std::abs(envN[0].Nmax - f1.N) < 1e-8 * std::max(1.0, std::abs(f1.N));
    if (envB.size() == 1) {
        const double myMin = std::min(f1.My, f2.My), myMax = std::max(f1.My, f2.My);
        const double vzMin = std::min(f1.Vz, f2.Vz), vzMax = std::max(f1.Vz, f2.Vz);
        envOk = envOk && std::abs(envB[0].MyMin - myMin) < 1e-8 * std::max(1.0, std::abs(myMin))
                     && std::abs(envB[0].MyMax - myMax) < 1e-8 * std::max(1.0, std::abs(myMax))
                     && std::abs(envB[0].VzMin - vzMin) < 1e-8 * std::max(1.0, std::abs(vzMin))
                     && std::abs(envB[0].VzMax - vzMax) < 1e-8 * std::max(1.0, std::abs(vzMax));
    }
    check("3D 非阶段静力回退的阶段 N 包络与梁包络与静力杆端力一致",
          envOk ? 1.0 : 0.0, 1.0, 0.0);

    bool dispOk = true;
    const auto fdisp = compute3DFinalStageDisplacement(m, rs);
    const auto denv = compute3DDisplacementEnvelope(m, rs);
    for (const auto& row : fdisp) {
        const int d = dm.safeDof(row.node, row.dof - 1);
        if (d < 0) { dispOk = false; break; }
        dispOk = dispOk && std::abs(row.minVal - U[d]) < 1e-12
                      && std::abs(row.maxVal - U[d]) < 1e-12;
    }
    for (const auto& row : denv) {
        const int d = dm.safeDof(row.node, row.dof - 1);
        if (d < 0) { dispOk = false; break; }
        dispOk = dispOk && std::abs(row.minVal - U[d]) < 1e-12
                      && std::abs(row.maxVal - U[d]) < 1e-12;
    }
    check("3D 非阶段静力回退的成桥位移与阶段位移包络等于静态 U",
          dispOk && !fdisp.empty() && !denv.empty() ? 1.0 : 0.0, 1.0, 0.0);

    const auto liveBeam = compute3DLiveBeamEnvelope(m);
    const auto liveStates = compute3DLiveBeamStateInfluences(m);
    const auto stageLive = compute3DStageLiveEnvelope(m, {2, 3});
    bool finite = true;
    for (const auto& row : liveBeam)
        finite = finite && std::isfinite(row.MyMin) && std::isfinite(row.MyMax)
                      && std::isfinite(row.VzMin) && std::isfinite(row.VzMax);
    check("3D 无 *STAGE 模型可出活载梁包络/完整状态影响线与 STAGE1 活载位移",
          !liveBeam.empty() && !liveStates.lanes.empty()
          && !liveStates.influences.empty() && stageLive.size() == 1
          && stageLive[0].stage == 1 && finite ? 1.0 : 0.0, 1.0, 0.0);
}

void test3DStageUnload() {
    std::printf("\n[3D-12a] 施工阶段卸荷（*STAGE_UNLOAD）\n");
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path();
    const std::string head =
        "*NODE\n1 0 0 0\n2 5 0 0\n3 10 0 0\n"
        "*ET\n1 BEAM\n*MP\n1 E=3e10 DENS=0\n"
        "*R\n1 A=0.25 IY=1 IZ=1 J=0.1 G=1.25e10\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
        "*BOUNDARY\n1 1-6 0\n";
    auto writeModel = [&](const std::string& tag, const std::string& tail) {
        const auto p = dir / ("stage_unload_" + tag + "_" + std::to_string(stamp) + ".dat");
        { std::ofstream out(p); out << head << tail << "\n*END\n"; }
        return p;
    };
    const std::string baseStage = "*STAGE\n1 ACTIVE=1,2\n2\n";
    const auto p_ok = writeModel("ok", baseStage +
        "*STAGE_LOAD\n1 NODE=3 DOF=3 VALUE=-10000\n"
        "*STAGE_UNLOAD\n2 NODE=3 DOF=3");
    Model3D m = readModel3D(p_ok.string());
    check("3D *STAGE_UNLOAD 解析节点/DOF",
          m.stages.size() == 2 && m.stages[1].unloadNodeDofs.size() == 1
          && m.stages[1].unloadNodeDofs[0].first == 3
          && m.stages[1].unloadNodeDofs[0].second == 3 ? 1.0 : 0.0, 1.0, 0.0);

    auto finalUz = [](const Model3D& mm, const std::vector<StageResult3D>& stages) {
        for (const auto& e : compute3DFinalStageDisplacement(mm, stages))
            if (e.node == 3 && e.dof == 3) return e.maxVal;
        return 1e9;
    };
    const auto rs = solveModel3DStages(m);
    const int d0 = rs[0].dm.safeDof(3, 2);
    const int d1 = rs[1].dm.safeDof(3, 2);
    const double u0 = d0 >= 0 ? rs[0].U[d0] : 0.0;
    const double u1 = d1 >= 0 ? rs[1].U[d1] : 0.0;
    const auto finalForces = compute3DFinalStageBeamForces(m, rs);
    double maxFinalForce = 0.0;
    for (const auto& f : finalForces)
        maxFinalForce = std::max({maxFinalForce, std::abs(f.N), std::abs(f.Vy),
                                  std::abs(f.Vz), std::abs(f.T), std::abs(f.My),
                                  std::abs(f.Mz)});
    check("3D 线性阶段卸荷：卸载增量抵消前阶段位移与成桥内力",
          std::abs(u0) > 1e-6 && std::abs(u0 + u1) < 1e-12
          && std::abs(finalUz(m, rs)) < 1e-12 && maxFinalForce < 1e-6 ? 1.0 : 0.0,
          1.0, 0.0);

    const auto rb = solveModel3DStagesBackward(m);
    const int dbr0 = rb[0].dm.safeDof(3, 2);
    const int dbr1 = rb[1].dm.safeDof(3, 2);
    const double ubFinal = dbr0 >= 0 ? rb[0].U[dbr0] : 1e9;
    const double ubFirst = dbr1 >= 0 ? rb[1].U[dbr1] : 0.0;
    check("3D 倒拆消费阶段卸荷：成桥态零荷载、前一阶段恢复加载态",
          rb.size() == 2 && rb[0].stage == 2 && rb[1].stage == 1
          && std::abs(ubFinal) < 1e-12 && std::abs(ubFirst - u0) < 1e-12 ? 1.0 : 0.0,
          1.0, 0.0);

    const Model3D refB = finalStageBucklingModel3D(m);
    check("3D 屈曲参考荷载消费阶段卸荷（末态无残余阶段荷载）",
          refB.loads.empty() ? 1.0 : 0.0, 1.0, 0.0);

    Model3D m_reload = m;
    m_reload.stages[1].loads.push_back({3, 3, -4000.0});
    const auto rs_reload = solveModel3DStages(m_reload);
    Model3D m_direct = m;
    m_direct.stages[0].loads.clear();
    m_direct.stages[1].loads = {{3, 3, -4000.0}};
    const auto rs_direct = solveModel3DStages(m_direct);
    const double uzReload = finalUz(m_reload, rs_reload);
    const double uzDirect = finalUz(m_direct, rs_direct);
    check("3D 同阶段先卸荷再加载：最终累计位移等于直接施加新荷载",
          std::abs(uzReload - uzDirect) < 1e-12
          && std::abs(uzReload - 0.4 * u0) < 1e-12 ? 1.0 : 0.0, 1.0, 0.0);

    auto rejects = [&](const std::string& tag, const std::string& tail) {
        const auto p = writeModel(tag, tail);
        bool threw = false;
        try { (void)readModel3D(p.string()); }
        catch (const std::exception&) { threw = true; }
        std::error_code ec; std::filesystem::remove(p, ec);
        return threw;
    };
    check("3D *STAGE_UNLOAD 拒绝越界 DOF/非 BEAM7 的 DOF7",
          rejects("dof8", baseStage + "*STAGE_UNLOAD\n2 NODE=3 DOF=8")
          && rejects("dof7", baseStage + "*STAGE_UNLOAD\n2 NODE=3 DOF=7") ? 1.0 : 0.0,
          1.0, 0.0);
    check("3D *STAGE_UNLOAD 拒绝重复卸荷与不存在阶段",
          rejects("dup", baseStage + "*STAGE_UNLOAD\n2 NODE=3 DOF=3\n2 NODE=3 DOF=3")
          && rejects("badstage", baseStage + "*STAGE_UNLOAD\n9 NODE=3 DOF=3") ? 1.0 : 0.0,
          1.0, 0.0);
    std::error_code ec;
    std::filesystem::remove(p_ok, ec);
}

void test3DStageBoundaryChanges() {
    std::printf("\n[3D-12b] 施工阶段支座增减（*STAGE_BOUNDARY / *STAGE_UNBOUNDARY）\n");
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path();
    const std::string head =
        "*NODE\n1 0 0 0\n2 5 0 0\n3 10 0 0\n"
        "*ET\n1 BEAM\n*MP\n1 E=3e10 DENS=0\n"
        "*R\n1 A=0.25 IY=1 IZ=1 J=0.1 G=1.25e10\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
        "*BOUNDARY\n1 1-6 0\n3 3 0\n";
    const auto p_ok = dir / ("stage_boundary_ok_" + std::to_string(stamp) + ".dat");
    {
        std::ofstream out(p_ok);
        out << head
            << "*STAGE\n1 ACTIVE=1,2\n2\n"
            << "*STAGE_LOAD\n1 NODE=2 DOF=3 VALUE=-10000\n"
            << "*STAGE_BOUNDARY\n2 NODE=2 DOF=3 VALUE=-0.001\n"
            << "*STAGE_UNBOUNDARY\n2 NODE=3 DOF=3\n*END\n";
    }
    Model3D m = readModel3D(p_ok.string());
    check("3D *STAGE_BOUNDARY 解析节点/DOF/VALUE",
          m.stages.size() == 2 && m.stages[1].addedConstraints.size() == 1
          && m.stages[1].addedConstraints[0].node == 2
          && m.stages[1].addedConstraints[0].dof == 3
          && std::abs(m.stages[1].addedConstraints[0].value + 0.001) < 1e-15 ? 1.0 : 0.0,
          1.0, 0.0);
    check("3D *STAGE_UNBOUNDARY 解析节点/DOF",
          m.stages[1].removedConstraints.size() == 1
          && m.stages[1].removedConstraints[0].first == 3
          && m.stages[1].removedConstraints[0].second == 3 ? 1.0 : 0.0,
          1.0, 0.0);

    const auto rs = solveModel3DStages(m);
    const int d2z = rs[1].dm.safeDof(2, 2);
    check("3D 阶段新增支座强制位移 = VALUE",
          d2z >= 0 ? rs[1].U[d2z] : 0.0, -0.001, 1e-9);
    Model3D m0 = m;
    m0.stages[1].addedConstraints.clear();
    m0.stages[1].removedConstraints.clear();
    const auto rs0 = solveModel3DStages(m0);
    const int d2z0 = rs0[1].dm.safeDof(2, 2);
    const double diff = std::abs((d2z >= 0 ? rs[1].U[d2z] : 0.0)
                                 - (d2z0 >= 0 ? rs0[1].U[d2z0] : 0.0));
    check("3D 阶段支座增减确实改变阶段解", diff > 1e-4 ? 1.0 : 0.0, 1.0, 0.0);

    const Model3D mfin = finalStageModel3D(m);
    bool hasAddedZero = false, hasRemoved = false;
    for (const auto& c : mfin.constraints) {
        if (c.node == 2 && c.dof == 3 && std::abs(c.value) < 1e-15) hasAddedZero = true;
        if (c.node == 3 && c.dof == 3) hasRemoved = true;
    }
    check("3D 成桥构型沿用最终阶段约束且约束值归零",
          hasAddedZero && !hasRemoved ? 1.0 : 0.0, 1.0, 0.0);
    bool backRejected = false;
    try { (void)solveModel3DStagesBackward(m); }
    catch (const std::exception&) { backRejected = true; }
    check("3D 倒拆显式拒绝阶段支座增减", backRejected ? 1.0 : 0.0, 1.0, 0.0);

    auto rejects = [&](const std::string& tag, const std::string& extra) {
        const auto p = dir / ("stage_boundary_bad_" + tag + "_"
                              + std::to_string(stamp) + ".dat");
        { std::ofstream out(p); out << head << extra << "\n*END\n"; }
        bool threw = false;
        try { (void)readModel3D(p.string()); }
        catch (const std::exception&) { threw = true; }
        std::error_code ec; std::filesystem::remove(p, ec);
        return threw ? 1.0 : 0.0;
    };
    check("3D *STAGE_UNBOUNDARY 解除不存在的基础约束拒绝",
          rejects("rem", "*STAGE\n1 ACTIVE=1,2\n2\n"
                          "*STAGE_UNBOUNDARY\n2 NODE=2 DOF=3"),
          1.0, 0.0);
    check("3D *STAGE_BOUNDARY 与未解除基础约束重复拒绝",
          rejects("dupbase", "*STAGE\n1 ACTIVE=1,2\n2\n"
                               "*STAGE_BOUNDARY\n2 NODE=1 DOF=2"),
          1.0, 0.0);
    check("3D *STAGE_BOUNDARY 同阶段重复新增拒绝",
          rejects("dupsame", "*STAGE\n1 ACTIVE=1,2\n2\n"
                               "*STAGE_BOUNDARY\n2 NODE=2 DOF=3\n"
                               "2 NODE=2 DOF=3"),
          1.0, 0.0);
    std::error_code ec;
    std::filesystem::remove(p_ok, ec);
}

DenseMat submatrix(const DenseMat& M, const int* idx, int n) {
    DenseMat S(n, n);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            S(r, c) = M(idx[r], idx[c]);
    return S;
}

Model3D straightBeam3D(double Lb, int nElem, double Em, double Am, double Im) {
    Model3D m;
    for (int i = 0; i <= nElem; ++i)
        m.nodes[i + 1] = Vec3(Lb * i / static_cast<double>(nElem), 0.0, 0.0);
    for (int e = 0; e < nElem; ++e) {
        Element3D el;
        el.id = e + 1;
        el.type = "BEAM";
        el.E = Em; el.A = Am;
        el.Iy = Im; el.Iz = Im; el.J = 1.0e-5; el.G = 8.0e10;
        el.n1 = e + 1; el.n2 = e + 2;
        m.elements.push_back(el);
    }
    return m;
}

constexpr double E  = 2.0e11;   // Pa（钢）
constexpr double A  = 0.02;     // m^2
constexpr double I  = 8.0e-4;   // m^4
constexpr double L  = 30.0;     // m
constexpr double P  = 1.0e5;    // N
constexpr double q  = 2.0e4;    // N/m

double nodalDisp(const Model2D& m, const ModelResult& r, int node, int dof) {
    std::vector<int> ids;
    for (const auto& [id, c] : m.nodes) ids.push_back(id);
    for (std::size_t i = 0; i < ids.size(); ++i)
        if (ids[i] == node) return r.U(3 * static_cast<int>(i) + (dof - 1));
    throw std::runtime_error("节点不存在: " + std::to_string(node));
}

void test3DCantilever() {
    std::printf("\n[8] 三维悬臂梁 端部集中力\n");
    const int n = 1;
    Model3D m = straightBeam3D(L, n, E, A, I);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    m.loads.push_back({n + 1, 2, -P});

    const std::vector<double> U = solveModel3D(m);
    // 梁沿 X、荷载沿 Y：弯曲发生在 X-Y 面内，用 Iz。
    check("端部挠度  δ=PL³/(3EIz)", U[6 * n + 1], -P * L * L * L / (3.0 * E * I));
}

void test3DAxialBar() {
    std::printf("\n[9] 三维桁架杆 轴向拉伸\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D el;
    el.id = 1; el.type = "TRUSS"; el.E = E; el.A = A; el.n1 = 1; el.n2 = 2;
    m.elements.push_back(el);
    for (int d = 1; d <= 3; ++d) m.constraints.push_back({1, d, 0.0});
    m.constraints.push_back({2, 2, 0.0});
    m.constraints.push_back({2, 3, 0.0});
    m.loads.push_back({2, 1, P});

    const std::vector<double> U = solveModel3D(m);
    // 纯桁架节点只有 3 个自由度：节点 2 起始于全局第 3 个自由度。
    check("轴向伸长  δ=PL/(EA)", U[3], P * L / (E * A));
}

void test3DSupportSettlement() {
    std::printf("\n[10] 三维 支座沉降（非零指定位移）\n");
    const int n = 1;
    const double settle = -0.005;
    Model3D m = straightBeam3D(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, settle});   // 固定端竖向沉降 5 mm
    for (int d = 3; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    // 不施加任何荷载：梁随支座整体下沉，且内部无变形。

    const std::vector<double> U = solveModel3D(m);
    check("固定端位移 = 沉降量", U[1], settle);
    check("自由端随支座整体下沉", U[6 * n + 1], settle);
    check("自由端无转角（无内力）", U[6 * n + 5], 0.0);
}

void test3DMixedBeamTruss() {
    std::printf("\n[11] 三维 梁+桁架混合（按节点分配自由度）\n");
    const double Lb = 10.0, Lt = 10.0;
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(Lb, 0.0, 0.0);
    m.nodes[3] = Vec3(Lb + Lt, 0.0, 0.0);
    Element3D beam;
    beam.id = 1; beam.type = "BEAM"; beam.E = E; beam.A = A;
    beam.Iy = I; beam.Iz = I; beam.J = 1.0e-5; beam.G = 8.0e10;
    beam.n1 = 1; beam.n2 = 2;
    Element3D truss;
    truss.id = 2; truss.type = "TRUSS"; truss.E = E; truss.A = A;
    truss.n1 = 2; truss.n2 = 3;
    m.elements.push_back(beam);
    m.elements.push_back(truss);

    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    m.constraints.push_back({3, 2, 0.0});   // 桁架端节点只约束横向
    m.constraints.push_back({3, 3, 0.0});
    m.loads.push_back({3, 1, P});

    // 梁轴向刚度与桁架轴向刚度串联：δ = P·(Lb/(EA) + Lt/(EA))
    const std::vector<double> U = solveModel3D(m);
    const double exact = P * (Lb / (E * A) + Lt / (E * A));
    // 节点 3 为纯桁架节点（3 自由度），起始于全局第 12 个自由度。
    check("串联轴向变形  δ=P(Lb+Lt)/(EA)", U[12], exact);
}

void test3DInfluenceSurfaceTransverse() {
    std::printf("\n[12] 三维 影响面横向维度\n");
    const char* cands[] = {"../verify_3d_influence_surface.dat",
                           "verify_3d_influence_surface.dat",
                           "../../verify_3d_influence_surface.dat"};
    std::string path;
    for (const char* c : cands) {
        std::ifstream probe(c);
        if (probe) { path = c; break; }
    }
    if (path.empty()) {
        std::printf("  [SKIP] 未找到 verify_3d_influence_surface.dat\n");
        return;
    }

    const Model3D m = readModel3D(path);
    const Model3D::Influence3D spec = m.influences.at(0);
    const auto vals = compute3DInfluenceSurface(m, spec, m.laneSurface);

    // 该算例中两条纵向桁架互相独立：
    //   加载在 y=0 线上的节点 2 → 影响本线，eta = L/(EA)
    //   加载在 y=1 线上的节点 4 → 与响应点无连接，eta = 0
    double eta_x2y1 = 0.0, eta_x2y3 = 0.0;
    bool hasA = false, hasB = false;
    for (auto [xn, yn, v] : vals) {
        if (xn == 2 && yn == 1) { eta_x2y1 = v; hasA = true; }
        if (xn == 2 && yn == 3) { eta_x2y3 = v; hasB = true; }
    }
    if (!hasA || !hasB) {
        std::printf("  [SKIP] 影响面输出缺少预期的 (x=2,y=1)/(x=2,y=3) 组合\n");
        return;
    }

    const double kAxial = 1.0 / (200.0e9 * 0.001);   // L/(EA)，L=1
    check("同纵向、y=0 横向：eta=L/(EA)", eta_x2y1, kAxial, 1e-6);
    check("同纵向、y=1 横向：eta=0（横向维度生效）", eta_x2y3, 0.0, 1e-6);
    if (std::abs(eta_x2y1 - eta_x2y3) < 1e-15) {
        ++g_fail;
        std::printf("  [FAIL] 不同横向位置得到相同影响值：横向维度未生效\n");
    } else {
        ++g_pass;
        std::printf("  [PASS] 不同横向位置影响值不同：横向维度已生效\n");
    }
}

void test3DBeamEnvelope() {
    std::printf("\n[22] 3D 梁内力包络与应力符号\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM";
    e.E = E; e.A = A; e.Iy = I; e.Iz = I;
    e.J = 1.0e-3; e.G = E / 2.6;   // 非零扭转刚度，避免 θx 零刚度自由度
    e.Wtop = 1.0e-4; e.Wbot = 1.0e-4; e.Wy = 1.0e-4;
    e.n1 = 1; e.n2 = 2;
    m.elements.push_back(e);
    for (int dof = 1; dof <= 6; ++dof) m.constraints.push_back({1, dof, 0.0});
    m.loads.push_back({2, 2, -P});   // 节点2 dof2（y 向）向下

    const std::vector<double> U = solveModel3D(m);
    const DofMap3D dm = buildDofMap3D(m);
    const Eigen::VectorXd fl = beam3DLocalEndForces(m, dm, e, U);

    // 恢复端力 fl(5)=+P·L（外反力），截面弯矩（下缘受拉正）= -fl(5) = -P·L。
    check("3D 悬臂 截面弯矩 Mz=-PL", -fl(5), -P * L);
    // 上缘应力 σ_top = N/A - Mz/Wtop = +PL/Wtop（受拉）
    check("3D 悬臂 上缘受拉 σ=PL/Wtop", -(-fl(5)) / e.Wtop, P * L / e.Wtop);

    std::vector<StageResult3D> stages;
    StageResult3D sr; sr.stage = 1; sr.dm = dm; sr.U = U;
    stages.push_back(sr);
    const auto env = compute3DBeamEnvelope(m, stages);
    check("3D 包络 MzMin=-PL（负值被捕获）", env[0].MzMin, -P * L);
    check("3D 包络 MzMax=0（j 端自由）", env[0].MzMax, 0.0, 1e-9);
}

void test3DTorsion() {
    std::printf("\n[23] 3D 梁扭转剪应力\n");
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L, 0.0, 0.0);
    Element3D e;
    e.id = 1; e.type = "BEAM";
    e.E = E; e.A = A; e.Iy = I; e.Iz = I;
    e.J = 1.0e-4; e.G = E / 2.6;
    e.Wtop = 1.0e-4; e.Wbot = 1.0e-4; e.Wy = 1.0e-4; e.Wt = 2.0e-4;
    e.n1 = 1; e.n2 = 2;
    m.elements.push_back(e);
    for (int dof = 1; dof <= 6; ++dof) m.constraints.push_back({1, dof, 0.0});
    const double Mx = 1.0e5;
    m.loads.push_back({2, 4, Mx});   // dof4 = θx（绕 x 轴扭矩）

    const std::vector<double> U = solveModel3D(m);
    const DofMap3D dm = buildDofMap3D(m);
    const Eigen::VectorXd fl = beam3DLocalEndForces(m, dm, e, U);
    check("3D 扭矩 T=Mx", -fl(3), Mx);
    check("3D 扭转剪应力 τ=T/Wt", -fl(3) / e.Wt, Mx / e.Wt);
}

void test3DObliqueCantilever() {
    std::printf("\n[3D] 斜置悬臂梁 端部横向集中力（坐标变换回归）\n");
    const double E = 2.06e11, A = 0.01, I = 1.0e-4, G = 7.9e10;
    const double P = 1.0e4;
    const double s = std::sqrt(0.5);
    const double L = 5.0;   // 梁轴长度

    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(L * s, L * s, 0.0);   // 45° 斜置
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.E = E; e.A = A; e.Iy = I; e.Iz = I; e.J = I; e.G = G;
    e.n1 = 1; e.n2 = 2;
    m.elements.push_back(e);
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});   // 固定端
    m.loads.push_back({2, 1, -P * s});   // 横向力 (-1,1)/√2
    m.loads.push_back({2, 2,  P * s});

    const std::vector<double> U = solveModel3D(m);
    const DofMap3D dm = buildDofMap3D(m);
    const double delta = P * L * L * L / (3.0 * E * I);
    check("斜置悬臂 u = -δ/√2", U[dm.dof(2, 0)], -delta * s);
    check("斜置悬臂 v = +δ/√2", U[dm.dof(2, 1)],  delta * s);
}

void test3DModalAndBuckling() {
    std::printf("\n[3D] 自振频率与线性屈曲\n");
    const double E = 2.06e11, A = 0.18, Iy = 0.3, Iz = 0.6, dens = 7850.0;
    const double L = 10.0;
    const int n = 20;   // 单元数（一致质量/几何刚度收敛足够快）

    // 简支梁：节点 1 约束 u,v,w,θx；末端约束 v,w,θx（允许 θy/θz 与轴向 u）
    auto makeModel = [&](double axialLoad) {
        Model3D m;
        for (int i = 0; i <= n; ++i)
            m.nodes[i + 1] = Vec3(L * i / n, 0.0, 0.0);
        for (int i = 1; i <= n; ++i) {
            Element3D e;
            e.id = i; e.type = "BEAM"; e.E = E; e.A = A;
            e.Iy = Iy; e.Iz = Iz; e.J = 0.0; e.G = 0.0; e.dens = dens;
            e.n1 = i; e.n2 = i + 1;
            m.elements.push_back(e);
        }
        m.constraints.push_back({1, 1, 0.0});   // 左铰：轴向 u
        for (int i = 1; i <= n + 1; ++i) {
            m.constraints.push_back({i, 4, 0.0});   // 全节点约束扭转 θx（桥面系横隔假定）
            if (i == 1 || i == n + 1) {
                m.constraints.push_back({i, 2, 0.0});   // v
                m.constraints.push_back({i, 3, 0.0});   // w
            }
        }
        if (axialLoad != 0.0) m.loads.push_back({n + 1, 1, axialLoad});
        return m;
    };

    // 一阶自振频率（弱轴弯曲）：f1 = (π/(2L²))·√(E·Iy/(ρA))
    {
        const Model3D m = makeModel(0.0);
        const ModalResult3D modal = computeNaturalFrequencies3D(m, 1);
        const double rhoA = dens * A;
        const double f1 = kPi / (2.0 * L * L) * std::sqrt(E * Iy / rhoA);
        if (modal.frequencies.empty()) {
            std::printf("  [FAIL] 3D 自振频率：无结果\n");
            ++g_fail;
        } else {
            check("3D 一阶自振频率 f1", modal.frequencies[0], f1, 1e-3);
        }
    }

    // 一阶屈曲因子：Pcr = π²·E·Iy/L²，λ = Pcr/P_ref
    {
        const double P_ref = 1.0e5;   // 参考轴压（压缩）
        const Model3D m = makeModel(-P_ref);
        const std::vector<double> lam = computeBucklingFactors3D(m, 1);
        const double Pcr = kPi * kPi * E * Iy / (L * L);
        if (lam.empty()) {
            std::printf("  [FAIL] 3D 屈曲因子：无结果\n");
            ++g_fail;
        } else {
            check("3D 一阶屈曲因子 λ=Pcr/P", lam[0], Pcr / P_ref, 1e-3);
        }
    }
}

void test3DVariableSection() {
    std::printf("\n[3D 变截面] 沿梁轴线性插值截面 + 锥形悬臂梁\n");
    const double E = 2.06e11, G = 7.9e10, L = 10.0;

    SectionProperties p0, p1;
    p0.A = 0.18; p0.Iy = 0.3; p0.Iz = 0.6; p0.J = 0.3;
    p1.A = 0.18; p1.Iy = 0.3; p1.Iz = 0.2; p1.J = 0.15;
    VariableSection vs;
    vs.control = {{0.0, p0}, {L, p1}};

    // 中点线性插值
    const SectionProperties mid = sectionAt(vs, 0.5 * L);
    check("变截面中点 Iz=(Iz1+Iz2)/2", mid.Iz, 0.5 * (0.6 + 0.2), 1e-12);
    check("变截面中点 J=(J1+J2)/2", mid.J, 0.5 * (0.3 + 0.15), 1e-12);

    // beamElementFromSection 取中点截面
    {
        const BeamElement b = beamElementFromSection(vs, 0.0, L, Vec3(0,0,0), Vec3(L,0,0), E, G);
        check("beamElementFromSection 中点 Iz", b.Iz, 0.4, 1e-12);
        check("beamElementFromSection 中点 J", b.J, 0.225, 1e-12);
    }

    // 锥形悬臂梁：N 段，每段取中点截面；与柔度积分 δ=P/E·∫(L-s)²/Iz(s)ds 对照
    const double P = 1.0e5;
    const int n = 50;
    Model3D m;
    for (int i = 0; i <= n; ++i)
        m.nodes[i + 1] = Vec3(L * i / n, 0.0, 0.0);
    for (int i = 1; i <= n; ++i) {
        const double s1 = L * (i - 1) / n, s2 = L * i / n;
        const SectionProperties sec = elementMidSection(vs, s1, s2);
        Element3D e;
        e.id = i; e.type = "BEAM"; e.E = E; e.G = G;
        e.A = sec.A; e.Iy = sec.Iy; e.Iz = sec.Iz; e.J = sec.J;
        e.n1 = i; e.n2 = i + 1;
        m.elements.push_back(e);
    }
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    for (int i = 2; i <= n + 1; ++i) {
        m.constraints.push_back({i, 3, 0.0});   // w
        m.constraints.push_back({i, 4, 0.0});   // θx
        m.constraints.push_back({i, 5, 0.0});   // θy
    }
    m.loads.push_back({n + 1, 2, -P});
    const std::vector<double> U = solveModel3D(m);
    const DofMap3D dm = buildDofMap3D(m);

    const int ni = 100000;
    double integral = 0.0;
    for (int i = 0; i <= ni; ++i) {
        const double s = L * i / ni;
        const double Iz = 0.6 - 0.04 * s;
        const double w = (i == 0 || i == ni) ? 0.5 : 1.0;
        integral += w * (L - s) * (L - s) / Iz;
    }
    integral *= L / ni;
    const double exact = P / E * integral;
    check("3D 锥形悬臂梁挠度（柔度积分）", U[dm.dof(n + 1, 1)], -exact, 5e-3);
}

void test3DBeam7Torsion() {
    std::printf("\n[7 自由度梁] 圣维南扭转 + 翘曲扭转\n");
    const double E = 2.06e11, G = 7.9e10, L = 5.0;
    const double A = 0.18, Iy = 0.4, Iz = 0.6, J = 0.3;
    const double T = 1.0e5;

    // (a) 纯圣维南（Iw=0，根部自由翘曲 φ 不约束）：θx = T·L/(G·J)
    {
        Model3D m;
        m.nodes[1] = Vec3(0, 0, 0);
        m.nodes[2] = Vec3(L, 0, 0);
        Element3D e;
        e.id = 1; e.type = "BEAM7"; e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz;
        e.J = J; e.G = G; e.Iw = 0.0; e.n1 = 1; e.n2 = 2;
        m.elements.push_back(e);
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});   // 根部 θx 固定，φ 自由
        m.loads.push_back({2, 4, T});   // 端部扭矩（dof 4 = θx）
        const std::vector<double> U = solveModel3D(m);
        const DofMap3D dm = buildDofMap3D(m);
        check("BEAM7 纯圣维南 θx=T·L/(G·J)", U[dm.dof(2, 3)], T * L / (G * J), 1e-9);
    }

    // (b) 纯翘曲（GJ=0，根部 θx、φ 均约束）：θx = T·L³/(3·E·Iw)
    {
        const double Iw = 0.05;
        Model3D m;
        m.nodes[1] = Vec3(0, 0, 0);
        m.nodes[2] = Vec3(L, 0, 0);
        Element3D e;
        e.id = 1; e.type = "BEAM7"; e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz;
        e.J = 0.0; e.G = G; e.Iw = Iw; e.n1 = 1; e.n2 = 2;
        m.elements.push_back(e);
        for (int d = 1; d <= 7; ++d) m.constraints.push_back({1, d, 0.0});   // 根部完全固定（含 φ）
        m.loads.push_back({2, 4, T});
        const std::vector<double> U = solveModel3D(m);
        const DofMap3D dm = buildDofMap3D(m);
        check("BEAM7 纯翘曲 θx=T·L³/(3·E·Iw)", U[dm.dof(2, 3)],
              T * L * L * L / (3.0 * E * Iw), 1e-9);
    }

    // (c) 纯翘曲悬臂梁：固定端双力矩 |B| = T·L
    {
        const double Iw = 0.05;
        Model3D m;
        m.nodes[1] = Vec3(0, 0, 0);
        m.nodes[2] = Vec3(L, 0, 0);
        Element3D e;
        e.id = 1; e.type = "BEAM7"; e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz;
        e.J = 0.0; e.G = G; e.Iw = Iw; e.n1 = 1; e.n2 = 2;
        m.elements.push_back(e);
        for (int d = 1; d <= 7; ++d) m.constraints.push_back({1, d, 0.0});
        m.loads.push_back({2, 4, T});
        const std::vector<double> U = solveModel3D(m);
        const DofMap3D dm = buildDofMap3D(m);
        const Eigen::VectorXd fl = beam7LocalEndForces(m, dm, e, U);
        check("BEAM7 固定端双力矩 |B|=T·L", std::abs(-fl(6)), T * L, 1e-9);
    }

    // (d) 约束扭转（GJ 与 EIw 共同作用）：θx = (T·L/(G·J))·[1−tanh(λL)/(λL)]
    {
        const double Iw = 0.05;
        const int n = 50;
        Model3D m;
        for (int i = 0; i <= n; ++i) m.nodes[i + 1] = Vec3(L * i / n, 0.0, 0.0);
        for (int i = 1; i <= n; ++i) {
            Element3D e;
            e.id = i; e.type = "BEAM7"; e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz;
            e.J = J; e.G = G; e.Iw = Iw; e.n1 = i; e.n2 = i + 1;
            m.elements.push_back(e);
        }
        for (int d = 1; d <= 7; ++d) m.constraints.push_back({1, d, 0.0});
        m.loads.push_back({n + 1, 4, T});
        const std::vector<double> U = solveModel3D(m);
        const DofMap3D dm = buildDofMap3D(m);
        const double lam = std::sqrt(G * J / (E * Iw));
        const double lamL = lam * L;
        const double exact = T * L / (G * J) * (1.0 - std::tanh(lamL) / lamL);
        check("BEAM7 约束扭转 θx（闭式）", U[dm.dof(n + 1, 3)], exact, 2e-3);
    }
}

void test3DBeam7Influence() {
    std::printf("\n[7 自由度梁] 影响线打通（跨中弯矩）\n");
    const double E = 2.06e11, G = 7.9e10, L = 10.0;
    const int n = 10;

    auto makeBeam = [&](const std::string& type) {
        Model3D m;
        for (int i = 0; i <= n; ++i) m.nodes[i + 1] = Vec3(L * i / n, 0.0, 0.0);
        for (int i = 1; i <= n; ++i) {
            Element3D e;
            e.id = i; e.type = type; e.E = E; e.A = 0.18;
            e.Iy = 0.4; e.Iz = 0.6; e.J = 0.3; e.G = G; e.Iw = 0.05;
            e.n1 = i; e.n2 = i + 1;
            m.elements.push_back(e);
        }
        m.constraints.push_back({1, 1, 0.0});   // u
        m.constraints.push_back({1, 2, 0.0});   // v
        m.constraints.push_back({1, 3, 0.0});   // w
        m.constraints.push_back({1, 4, 0.0});   // θx（除刚体扭转）
        m.constraints.push_back({n + 1, 2, 0.0});
        m.constraints.push_back({n + 1, 3, 0.0});
        return m;
    };

    Model3D::Lane3D lane;
    for (int i = 1; i <= n + 1; ++i) lane.nodes.push_back(i);
    lane.dof = 2;

    const auto eta7 = compute3DBeamMomentInfluence(makeBeam("BEAM7"), 5, "MZ", 2, lane);
    const auto eta6 = compute3DBeamMomentInfluence(makeBeam("BEAM"), 5, "MZ", 2, lane);

    double peak = 0.0, maxDiff = 0.0;
    for (std::size_t k = 0; k < eta7.size(); ++k) {
        peak = std::max(peak, std::abs(eta7[k]));
        maxDiff = std::max(maxDiff, std::abs(eta7[k] - eta6[k]));
    }
    check("BEAM7 跨中弯矩影响线峰值 L/4", peak, L / 4.0, 1e-9);
    check("BEAM7 与 BEAM 弯矩影响线一致", maxDiff, 0.0, 1e-12);
}

void testBeamElementUnification() {
    std::printf("\n[统一单元] BeamElement 与 EulerBeam2D / beam3D* 逐元素等价\n");
    const double E  = 2.06e11;
    const double A  = 0.18;
    const double I  = 0.6;
    const double Iy = 0.4;
    const double J  = 0.32;
    const double G  = 7.9e10;
    const double L  = 8.0;
    const double Phi = 0.4;   // 任意剪切参数

    // 12 自由度 -> 平面内 [u1,v1,θz1,u2,v2,θz2] 的子集索引
    const int idx[6] = {0, 1, 5, 6, 7, 11};

    // (a) 3D 局部刚度：BeamElement(Phi=0) == beam3DLocalStiffness
    {
        BeamElement b;
        b.E = E; b.A = A; b.Iy = Iy; b.Iz = I; b.J = J; b.G = G;
        b.x0 = Eigen::Vector3d(0, 0, 0);
        b.x1 = Eigen::Vector3d(L, 0, 0);
        checkMat("BeamElement.localStiffness == beam3DLocalStiffness",
                 b.localStiffness(), beam3DLocalStiffness(E, A, Iy, I, J, G, L));
    }

    // (b) 3D 坐标变换：BeamElement == beam3DTransformation
    {
        BeamElement b;
        b.x0 = Eigen::Vector3d(3, 1, 2);
        b.x1 = Eigen::Vector3d(7, -2, 5);
        checkMat("BeamElement.transformation == beam3DTransformation",
                 b.transformation(), beam3DTransformation(b.x0, b.x1));
    }

    // (c) 2D 平面内整体刚度（Phi=0）：BeamElement(z=0) == EulerBeam2D
    {
        EulerBeam2D b2;
        b2.E = E; b2.A = A; b2.I = I;
        b2.x0 = Eigen::Vector2d(2, 1);
        b2.x1 = Eigen::Vector2d(6, 4);
        BeamElement b;
        b.E = E; b.A = A; b.Iz = I; b.Iy = 0.0; b.J = 0.0; b.G = 0.0;
        b.x0 = Eigen::Vector3d(2, 1, 0);
        b.x1 = Eigen::Vector3d(6, 4, 0);
        checkMat("BeamElement(2D) 整体刚度 == EulerBeam2D 刚度",
                 submatrix(b.stiffness(), idx, 6), b2.stiffness(0.0));
    }

    // (d) 2D Timoshenko 局部刚度（Phi）：BeamElement(PhiZ=Phi) == EulerBeam2D(Phi)
    {
        EulerBeam2D b2;
        b2.E = E; b2.A = A; b2.I = I;
        b2.x0 = Eigen::Vector2d(0, 0);
        b2.x1 = Eigen::Vector2d(L, 0);
        BeamElement b;
        b.E = E; b.A = A; b.Iz = I; b.Iy = 0.0; b.J = 0.0; b.G = 0.0; b.PhiZ = Phi;
        b.x0 = Eigen::Vector3d(0, 0, 0);
        b.x1 = Eigen::Vector3d(L, 0, 0);
        checkMat("BeamElement(2D,Timoshenko) 局部刚度 == EulerBeam2D(Phi)",
                 submatrix(b.localStiffness(), idx, 6), b2.localStiffness(Phi));
    }

    // (e) 一致质量矩阵平面内等价
    {
        const double rhoA = 7850.0 * A;
        EulerBeam2D b2;
        b2.E = E; b2.A = A; b2.I = I;
        b2.x0 = Eigen::Vector2d(0, 0);
        b2.x1 = Eigen::Vector2d(L, 0);
        BeamElement b;
        b.E = E; b.A = A; b.Iz = I; b.Iy = 0.0; b.J = 0.0; b.G = 0.0;
        b.x0 = Eigen::Vector3d(0, 0, 0);
        b.x1 = Eigen::Vector3d(L, 0, 0);
        checkMat("BeamElement 平面内质量 == EulerBeam2D 质量",
                 submatrix(b.consistentMassMatrix(rhoA), idx, 6), b2.consistentMassMatrix(rhoA));
    }

    // (f) 几何刚度平面内等价
    {
        const double N = 1.2e6;
        BeamElement b;
        b.E = E; b.A = A; b.Iz = I; b.Iy = 0.0; b.J = 0.0; b.G = 0.0;
        b.x0 = Eigen::Vector3d(0, 0, 0);
        b.x1 = Eigen::Vector3d(L, 0, 0);
        checkMat("BeamElement 平面内几何刚度 == beamGeometricStiffness2D",
                 submatrix(b.geometricStiffness(N), idx, 6), beamGeometricStiffness2D(N, L));
    }
}

void testDofMapUnification() {
    std::printf("\n[统一自由度表] 2D 装配刚度 == 3D 刚度平面内子矩阵\n");
    const double E = 2.06e11, A = 0.18, I = 0.6;

    // 2D：两段连续梁 (0,0)-(4,3)-(8,0)，含斜杆
    Model2D m2;
    m2.nodes[1] = Eigen::Vector2d(0.0, 0.0);
    m2.nodes[2] = Eigen::Vector2d(4.0, 3.0);
    m2.nodes[3] = Eigen::Vector2d(8.0, 0.0);
    for (int k = 1; k <= 2; ++k) {
        Model2D::Element el;
        el.id = k; el.type = "BEAM"; el.E = E; el.A = A; el.I = I; el.conn = {k, k + 1};
        m2.elements.push_back(el);
    }
    const DofMap dm2 = buildDofMap2D(m2);

    // 2D 刚度：用统一自由度表 + 通用 assemble 装配
    std::vector<DenseMat> kes;
    std::vector<std::vector<int>> gdofs;
    for (const auto& el : m2.elements) {
        EulerBeam2D b;
        b.E = el.E; b.A = el.A; b.I = el.I;
        b.x0 = m2.nodes.at(el.conn[0]);
        b.x1 = m2.nodes.at(el.conn[1]);
        kes.push_back(b.stiffness(0.0));
        std::vector<int> g;
        for (int n : el.conn)
            for (int d = 0; d < 3; ++d)
                g.push_back(dm2.dof(n, d));
        gdofs.push_back(g);
    }
    const SparseMat K2 = assemble(kes, gdofs, dm2.nDofs);

    // 3D 同构模型（z=0，Iz=I，Iy=J=0）
    Model3D m3;
    for (const auto& [id, x] : m2.nodes) m3.nodes[id] = Vec3(x(0), x(1), 0.0);
    for (const auto& el : m2.elements) {
        Element3D e;
        e.id = el.id; e.type = "BEAM"; e.E = el.E; e.A = el.A;
        e.Iz = el.I; e.Iy = 0.0; e.J = 0.0; e.G = 0.0;
        e.n1 = el.conn[0]; e.n2 = el.conn[1];
        m3.elements.push_back(e);
    }
    // 2D = 3D 且面外自由度（w,θx,θy）被约束；否则这些自由度零刚度会触发装配诊断。
    for (const auto& [id, x] : m3.nodes) {
        m3.constraints.push_back({id, 3, 0.0});
        m3.constraints.push_back({id, 4, 0.0});
        m3.constraints.push_back({id, 5, 0.0});
    }
    const Assembled3D a3 = assembleModel3D(m3);
    const DofMap& dm3 = a3.dm;

    // 抽取 3D 刚度的平面内 [u,v,θz] 子矩阵
    std::vector<int> sub3;
    for (std::size_t k = 0; k < dm2.nodeIds.size(); ++k) {
        const int node = dm2.nodeIds[k];
        sub3.push_back(dm3.dof(node, 0));
        sub3.push_back(dm3.dof(node, 1));
        sub3.push_back(dm3.dof(node, 5));
    }
    DenseMat K3sub(static_cast<int>(sub3.size()), static_cast<int>(sub3.size()));
    for (std::size_t r = 0; r < sub3.size(); ++r)
        for (std::size_t c = 0; c < sub3.size(); ++c)
            K3sub(static_cast<int>(r), static_cast<int>(c)) = a3.K0.coeff(sub3[r], sub3[c]);

    checkMat("2D 装配刚度 == 3D 刚度平面内子矩阵", K2.toDense(), K3sub);
}

void testUnifiedEndForces() {
    std::printf("\n[统一内力] BeamElement.localEndForces == beam3DLocalEndForces\n");
    const double E = 2.06e11, A = 0.18, Iy = 0.4, Iz = 0.6, J = 0.32, G = 7.9e10;

    Model3D m;
    m.nodes[1] = Vec3(1.0, 2.0, 0.5);
    m.nodes[2] = Vec3(5.0, -1.0, 3.0);
    Element3D e;
    e.id = 1; e.type = "BEAM"; e.E = E; e.A = A; e.Iy = Iy; e.Iz = Iz; e.J = J; e.G = G;
    e.n1 = 1; e.n2 = 2;
    m.elements.push_back(e);

    // 任意一组全局位移（含所有 6 个自由度）
    const DofMap dm = buildDofMap3D(m);
    std::vector<double> U(dm.nDofs, 0.0);
    const double vals[6] = {0.001, -0.002, 0.003, 0.004, -0.005, 0.006};
    for (int k = 0; k < 6; ++k) {
        U[dm.dof(1, k)] = vals[k];
        U[dm.dof(2, k)] = -0.5 * vals[k];
    }

    const Eigen::VectorXd fl3 = beam3DLocalEndForces(m, dm, e, U);

    BeamElement b;
    b.E = E; b.A = A; b.Iy = Iy; b.Iz = Iz; b.J = J; b.G = G;
    b.x0 = m.nodes.at(1); b.x1 = m.nodes.at(2);
    Eigen::Matrix<double, 12, 1> ug;
    for (int k = 0; k < 6; ++k) {
        ug(k)     = U[dm.dof(1, k)];
        ug(6 + k) = U[dm.dof(2, k)];
    }
    const Eigen::VectorXd flu = b.localEndForces(ug);

    checkMat("BeamElement.localEndForces == beam3DLocalEndForces", flu, fl3);
}

void testElasticSupport() {
    std::printf("\n[弹性支承] 悬臂梁端部弹簧\n");
    const double E = 2.0e11, A = 0.02, I = 1.0e-4, L = 5.0;
    const double k = 1.0e6, P = 1.0e4;
    const double kBeam = 3.0 * E * I / (L * L * L);   // 悬臂端部刚度

    // 2D：端部集中力 + 端部弹簧
    {
        Model2D m;
        m.nodes[1] = Eigen::Vector2d(0.0, 0.0);
        m.nodes[2] = Eigen::Vector2d(L, 0.0);
        Model2D::Element el;
        el.id = 1; el.type = "BEAM"; el.E = E; el.A = A; el.I = I; el.conn = {1, 2};
        m.elements.push_back(el);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({1, 3, 0.0});
        m.constraints.push_back({2, 2, 0.0, k});   // 端部竖向弹簧
        m.loads.push_back({2, 2, -P});
        const ModelResult r = solveModel2D(m);
        check("2D 端部弹簧+集中力 δ=P/(k+3EI/L³)",
              nodalDisp(m, r, 2, 2), -P / (k + kBeam));
    }

    // 2D：端部弹簧沉降（value≠0），无荷载
    {
        const double u0 = 0.01;
        Model2D m;
        m.nodes[1] = Eigen::Vector2d(0.0, 0.0);
        m.nodes[2] = Eigen::Vector2d(L, 0.0);
        Model2D::Element el;
        el.id = 1; el.type = "BEAM"; el.E = E; el.A = A; el.I = I; el.conn = {1, 2};
        m.elements.push_back(el);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({1, 3, 0.0});
        m.constraints.push_back({2, 2, u0, k});   // 弹簧基准位移 u0
        const ModelResult r = solveModel2D(m);
        check("2D 端部弹簧沉降 δ=k·u0/(k+3EI/L³)",
              nodalDisp(m, r, 2, 2), k * u0 / (k + kBeam));
    }

    // 3D：同构悬臂（z=0 平面内，绕 z 弯）
    {
        Model3D m3;
        m3.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m3.nodes[2] = Vec3(L, 0.0, 0.0);
        Element3D e;
        e.id = 1; e.type = "BEAM"; e.E = E; e.A = A; e.Iy = I; e.Iz = I; e.J = 0.0; e.G = 0.0;
        e.n1 = 1; e.n2 = 2;
        m3.elements.push_back(e);
        for (int d = 1; d <= 6; ++d) m3.constraints.push_back({1, d, 0.0});
        m3.constraints.push_back({2, 3, 0.0});   // w
        m3.constraints.push_back({2, 4, 0.0});   // θx
        m3.constraints.push_back({2, 5, 0.0});   // θy
        m3.constraints.push_back({2, 2, 0.0, k});   // v 弹簧
        m3.loads.push_back({2, 2, -P});
        const std::vector<double> U = solveModel3D(m3);
        const DofMap3D dm = buildDofMap3D(m3);
        check("3D 端部弹簧+集中力 δ=P/(k+3EIz/L³)",
              U[dm.dof(2, 1)], -P / (k + kBeam));
    }
}

void testJtgD60AutoLaneLoad() {
    std::printf("\n[规范荷载库] JTG D60 自动车道荷载\n");
    const double L = 30.0;
    Model3D m;
    for (int i = 0; i <= 6; ++i) m.nodes[i + 1] = Vec3(L * i / 6, 0.0, 0.0);

    Model3D::Lane3D lane;
    lane.nodes = {1, 2, 3, 4, 5, 6, 7};
    lane.dof = 2;
    lane.autoCode = true;
    m.lanes.push_back(lane);

    m.laneSurface.xNodes = {1, 2, 3, 4, 5, 6, 7};
    m.laneSurface.yNodes = {1};
    m.laneSurface.laneCount = 3;
    m.laneSurface.autoCode = true;

    applyJtgD60LaneLoads(m);

    check("自动 qk=-10.5kN/m（向下）", m.lanes[0].q, -10500.0, 1e-12);
    check("自动 Pk(L=30)=-320kN", m.lanes[0].p, -jtgD60LaneLoadPk(L), 1e-9);
    check("影响面 qk=-10.5kN/m", m.laneSurface.q, -10500.0, 1e-12);
    check("影响面 3 车道折减 0.78", m.laneSurface.reduction, 0.78, 1e-12);

    // 2D *LANE_LOAD CODE=JTG_D60
    {
        Model2D m2;
        m2.nodes[1] = Eigen::Vector2d(0.0, 0.0);
        m2.nodes[2] = Eigen::Vector2d(15.0, 0.0);
        m2.nodes[3] = Eigen::Vector2d(30.0, 0.0);
        Model2D::LaneLoad ll;
        ll.id = 1; ll.nodes = {1, 2, 3}; ll.dir = "GY"; ll.autoCode = true;
        m2.laneLoads.push_back(ll);
        applyJtgD60LaneLoads2D(m2);
        check("2D 自动 qk=-10.5kN/m", m2.laneLoads[0].q, -10500.0, 1e-12);
        check("2D 自动 Pk(L=30)=-320kN", m2.laneLoads[0].P, -jtgD60LaneLoadPk(L), 1e-9);
    }
}

} // namespace

// ============================================================
// [18] 压缩输入语法（*FILL / *DO / 索引表达式）
// ============================================================
// 导出的 .dat 允许把等间距节点写成起止两点 + *FILL，把规则排列的单元写成
// *DO/*ENDDO 循环。这两个特性只要有一个读错，模型就"少几个单元/节点"而
// 不报错——力学结果全错但看不出错在哪。所以用同一模型的两种写法对拍：
// 解析结果必须逐字段相同。这是"导出器可以放心压缩"的前提。
void testCompactInput() {
    std::printf("\n[18] 压缩输入语法 *FILL / *DO 与逐行展开写法对拍\n");

    // 展开写法：节点 1001..1011（x = 0,10,…,100），
    //   单元 1..10  ：1001-1002, 1002-1003, …（步长 1）
    //   单元 21..25 ：1001-1003, 1003-1005, …（步长 2，验证 2*I+c 系数）
    //   单元 26     ：1001-1011，带单元级 W= 覆盖
    const std::string full =
        "*NODE\n"
        "1001 0 0 0\n1002 10 0 0\n1003 20 0 0\n1004 30 0 0\n1005 40 0 0\n"
        "1006 50 0 0\n1007 60 0 0\n1008 70 0 0\n1009 80 0 0\n1010 90 0 0\n"
        "1011 100 0 0\n"
        "*ET\n1 BEAM\n"
        "*MP\n1 E=3.0e10 DENS=2500\n"
        "*R\n1 A=1.0 IY=0.1 IZ=0.2 J=0.3 G=1.2e10\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n"
        "*EN,1,1001,1002\n*EN,2,1002,1003\n*EN,3,1003,1004\n*EN,4,1004,1005\n"
        "*EN,5,1005,1006\n*EN,6,1006,1007\n*EN,7,1007,1008\n*EN,8,1008,1009\n"
        "*EN,9,1009,1010\n*EN,10,1010,1011\n"
        "*EN,21,1001,1003\n*EN,22,1003,1005\n*EN,23,1005,1007\n"
        "*EN,24,1007,1009\n*EN,25,1009,1011\n"
        "*EN,26,1001,1011 W=88.5\n"
        "*END\n";

    // 压缩写法：节点只剩首末两点；单元全部走循环
    const std::string compact =
        "*NODE\n"
        "1001 0 0 0\n1011 100 0 0\n"
        "*FILL 1001 1011\n"
        "*ET\n1 BEAM\n"
        "*MP\n1 E=3.0e10 DENS=2500\n"
        "*R\n1 A=1.0 IY=0.1 IZ=0.2 J=0.3 G=1.2e10\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n"
        "*DO I 1 10\n*EN,I,I+1000,I+1001\n*ENDDO\n"
        "*DO I 21 25\n*EN,I,2*I+959,2*I+961\n*ENDDO\n"
        "*EN,26,1001,1011 W=88.5\n"
        "*END\n";

    const std::string pf = "_tmp_compact_full.dat";
    const std::string pc = "_tmp_compact_compact.dat";
    {
        std::ofstream f(pf); f << full;
        std::ofstream g(pc); g << compact;
    }
    const Model3D a = readModel3D(pf);
    const Model3D b = readModel3D(pc);
    std::remove(pf.c_str());
    std::remove(pc.c_str());

    check("*FILL 补齐节点数", static_cast<double>(b.nodes.size()),
          static_cast<double>(a.nodes.size()));
    check("*DO 展开单元数", static_cast<double>(b.elements.size()),
          static_cast<double>(a.elements.size()));

    double nerr = 0.0;
    for (const auto& kv : a.nodes) {
        const auto it = b.nodes.find(kv.first);
        if (it == b.nodes.end()) { nerr = 1e9; break; }
        nerr = std::max(nerr, (kv.second - it->second).cwiseAbs().maxCoeff());
    }
    check("*FILL 插值坐标", nerr, 0.0);

    // 单元按 id 排序后逐项对齐（*DO 段与直接写法的书写顺序不同）
    auto byId = [](const Model3D& m3) {
        std::vector<Element3D> v = m3.elements;
        std::sort(v.begin(), v.end(),
                  [](const Element3D& x, const Element3D& y) { return x.id < y.id; });
        return v;
    };
    const std::vector<Element3D> ea = byId(a), eb = byId(b);
    double cerr = 0.0, perr = 0.0;
    for (std::size_t k = 0; k < std::min(ea.size(), eb.size()); ++k) {
        if (ea[k].n1 != eb[k].n1 || ea[k].n2 != eb[k].n2) cerr = 1e9;
        if (ea[k].id != eb[k].id) perr = 1e9;
    }
    check("*DO 索引表达式求值（含 2*I+c）", cerr, 0.0);
    check("*DO 单元编号", perr, 0.0);

    // 循环体内的 W= 覆盖：压缩后必须仍带在最后一根单元上
    check("循环外单元级 W= 覆盖仍生效",
          eb.empty() ? -1.0 : eb.back().w, 88.5);

    // 端点引用不存在的节点：必须只是告警，不能让整份文件解析失败
    {
        const std::string pbad = "_tmp_compact_badfill.dat";
        { std::ofstream f(pbad);
          f << "*NODE\n1001 0 0 0\n*FILL 1001 9999\n*END\n"; }
        bool threw = false;
        try { readModel3D(pbad); } catch (const std::exception&) { threw = true; }
        std::remove(pbad.c_str());
        check("*FILL 悬空引用不中断解析", threw ? 0.0 : 1.0, 1.0);
    }
}

// 施工阶段索张拉（*STAGE 的 TENSION= / L0=）。
//
// 为什么这个模型值得做成回归：调索的整条链路（目标索力 → 反算无应力索长 →
// 折成初应变 → 增量求解 → 用累积变形后的弦长回算索力 → 再修索长）里，
// 只要有一环方向错（索长反了、等效荷载加错端、弦长漏了累积位移），
// 结果都会"看起来像个索力"，不会崩、不会报错。所以必须用能闭式求解的模型。
//
// 模型：竖向索（L=10 m、EA=1e8 N）上端固结；下端节点只约束 x/y，竖向挂一根
// k=2e7 N/m 的弹簧，并作用 W=100 kN 向下荷载。
//   阶段 1：激活索 + W。此时索力不是 100 kN——弹簧按刚度比分担：
//           u₁ = −W/(EA/L + k) = −3.333 mm，T₁ = EA·(L−u₁)/L = 33.33 kN
//   阶段 2：不给荷载，TENSION=1:500 kN。
//
// 收敛后必须**同时**满足三条，缺一不能算对：
//   (a) 索力 = 500 kN                     ← 迭代真的命中目标
//   (b) 节点 2 总位移 = (500−100)/k = 20 mm ← 总量满足静力平衡（独立于迭代）
//   (c) L0 = (10−0.02)/(1+500k/1e8) = 9.9303 m ← 索长反算的闭式解
// 只凑 (a) 很容易：把 L0 直接算成"弦长/(1+T/EA)"也能让回算索力等于目标，
// 但那样位移是错的——(b) 就是用来抓这个的。
void test3DStageCableTension() {
    std::printf("\n[24] 施工阶段索张拉（目标索力 → 无应力索长）\n");
    const double EA = 1.0e8, Lc = 10.0, kSpring = 2.0e7;
    const double W = 100e3, Ttar = 500e3;

    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, Lc);
    m.nodes[2] = Vec3(0.0, 0.0, 0.0);
    Element3D c;
    c.id = 1; c.type = "CABLE";
    c.E = 2.0e11; c.A = EA / 2.0e11;      // EA = 1e8 N
    c.n1 = 1; c.n2 = 2;
    m.elements.push_back(c);
    for (int d = 1; d <= 3; ++d) m.constraints.push_back({1, d, 0.0});
    m.constraints.push_back({2, 1, 0.0});
    m.constraints.push_back({2, 2, 0.0});
    m.constraints.push_back({2, 3, 0.0, kSpring});   // 竖向弹性支承

    Model3D::Stage3D s1; s1.id = 1; s1.activate = {1};
    s1.loads.push_back({2, 3, -W});
    Model3D::Stage3D s2; s2.id = 2;
    s2.tensions.push_back({1, Ttar});
    m.stages = {s1, s2};

    const auto rs = solveModel3DStages(m);
    check("阶段数", static_cast<double>(rs.size()), 2.0);
    if (rs.size() != 2) return;

    // ---- 阶段 1：没有目标索力时，索力由刚度比分配 ----
    const double u1 = -W / (EA / Lc + kSpring);
    const double T1 = EA * (-u1) / Lc;          // 节点下移 u1<0，弦长 = L−u1，L0 = L
    check("阶段1 索力 = EA(L−u₁)/L", rs[0].cables.at(0).T, T1, 1e-9);
    check("阶段1 无目标索力（target=0）", rs[0].cables.at(0).target, 0.0);

    // ---- 阶段 2：张拉到 500 kN ----
    const CableStageState3D& c2 = rs[1].cables.at(0);
    check("阶段2 索力 = 目标 500 kN", c2.T, Ttar, 0.02);
    check("阶段2 报告的偏差 < 1e-3", c2.dev, 0.0, 1.0);      // dev 本身，非负
    check("阶段2 报告的偏差确实很小", c2.dev < 1e-3 ? 1.0 : 0.0, 1.0);

    // ---- 总位移与索长：独立于迭代的两条物理约束 ----
    const DofMap3D& dm2 = rs[1].dm;
    const int dz = dm2.safeDof(2, 2);
    const int dz1 = rs[0].dm.safeDof(2, 2);
    const double uTot = (dz1 >= 0 ? rs[0].U[dz1] : 0.0) + (dz >= 0 ? rs[1].U[dz] : 0.0);
    // 容差 1e-4：线性阶段求解的切线是 EA/L（L 为几何长度），索力关系按
    // EA/L0，两者相差弹性应变 T/EA ≈ 0.5%，表现在位移上实测 1.5e-5。
    // 这条判据之所以能压这么紧，是因为张拉增量按**索力状态**算
    // （ΔP = N目标 − N当前）；早期按"参考几何上的初张力"算时，同样的模型
    // 偏差是 2.5e-1，两者差四个数量级。
    check("总位移 ≈ (T−W)/k = 20 mm", uTot, (Ttar - W) / kSpring, 1e-4);

    const double chordEnd = Lc - uTot;
    const double L0exact = chordEnd / (1.0 + Ttar / EA);
    check("无应力索长 L0 闭式解", c2.L0, L0exact, 0.01);
    check("L0 比几何长度短（张拉=缩短下料）", c2.L0 < Lc ? 1.0 : 0.0, 1.0);

    // ---- 负例：编错了必须立刻报错，不能静默算出一个像样的数 ----
    auto expectThrow = [](const std::string& name, const Model3D& mm) {
        bool threw = false;
        try { solveModel3DStages(mm); } catch (const std::exception&) { threw = true; }
        check(name, threw ? 1.0 : 0.0, 1.0);
    };

    {   // 目标索力指向梁单元
        Model3D bad = m;
        bad.stages = {s2};
        bad.stages[0].tensions = {{1, Ttar}};
        bad.elements[0].type = "BEAM";
        bad.elements[0].Iy = bad.elements[0].Iz = 1e-3;
        bad.elements[0].J = 1e-3; bad.elements[0].G = 1e11;
        expectThrow("TENSION 指向非索单元 → 报错", bad);
    }
    {   // 目标索力 ≤ 0
        Model3D bad = m;
        bad.stages = {s2};
        bad.stages[0].tensions = {{1, 0.0}};
        expectThrow("TENSION ≤ 0 → 报错（放张须用 L0=）", bad);
    }
    {   // 本阶段未激活的索
        Model3D bad = m;
        Model3D::Stage3D s; s.id = 1; s.tensions = {{1, Ttar}};   // 没 ACTIVE
        bad.stages = {s};
        expectThrow("TENSION 指向本阶段未激活单元 → 报错", bad);
    }
    {   // 同一根索既给目标索力又给索长
        Model3D bad = m;
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        s.tensions = {{1, Ttar}};
        s.unstrained = {{1, 9.93}};
        bad.stages = {s};
        expectThrow("TENSION 与 L0 同时给同一根索 → 报错", bad);
    }

    // ---- 无张拉规格时行为不变：应与单独 solveModel3D 完全一致 ----
    {
        Model3D plain = m;
        plain.stages = {s1};
        const auto rp = solveModel3DStages(plain);
        Model3D once;
        once.nodes = m.nodes;
        once.constraints = m.constraints;
        once.loads = s1.loads;
        once.elements = m.elements;
        const std::vector<double> Uref = solveModel3D(once);
        const double dmax = [&] {
            double d = 0.0;
            for (std::size_t k = 0; k < Uref.size() && k < rp[0].U.size(); ++k)
                d = std::max(d, std::abs(Uref[k] - rp[0].U[k]));
            return d;
        }();
        check("无 TENSION 时阶段解与单次求解一致", dmax, 0.0, 1e-12);
    }
}

// 简支梁（沿 +x，竖向弯曲绕 y）的最小模型：两端铰支，只留竖向弯曲 + 轴向滑移。
Model3D prestressBeam(bool cantilever, double e) {
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(10.0, 0.0, 0.0);
    Element3D b;
    b.id = 1; b.type = "BEAM";
    b.E = 2.0e11; b.A = 0.01; b.Iy = b.Iz = 0.01; b.J = 1e-4; b.G = 8.0e10;
    b.n1 = 1; b.n2 = 2;
    m.elements.push_back(b);
    if (cantilever) {
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0});
    } else {
        m.constraints.push_back({1, 1, 0.0});   // 轴向固定
        m.constraints.push_back({1, 2, 0.0}); m.constraints.push_back({1, 3, 0.0});
        m.constraints.push_back({1, 4, 0.0}); m.constraints.push_back({1, 6, 0.0});
        m.constraints.push_back({2, 2, 0.0}); m.constraints.push_back({2, 3, 0.0});
        m.constraints.push_back({2, 4, 0.0}); m.constraints.push_back({2, 6, 0.0});
    }
    return m;
}

void test3DStagePrestress() {
    std::printf("\n[25] 施工阶段预应力（等效荷载法：轴压 + 偏心弯矩）\n");
    const double Pe = 1.0e6, e = -0.5;     // 筋在下缘（e<0）

    // ---- 判据 1：轴压效应（简支梁，直线筋）----
    {
        Model3D m = prestressBeam(false, e);
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1};
        ps.P = Pe; ps.e = e; ps.loss = 1.0;
        s.prestresses.push_back(ps);
        m.stages = {s};
        const auto rs = solveModel3DStages(m);
        check("阶段数", static_cast<double>(rs.size()), 1.0);
        // 轴向：节点 1 固定，节点 2 向 −x 移动，N = −Pe。
        const int ux = rs[0].dm.safeDof(2, 0);
        check("梁轴压位移 = −Pe·L/(EA)", rs[0].U[ux], -Pe * 10.0 / (2e11 * 0.01), 1e-9);
    }

    // ---- 判据 2：PRESTRESS 与手工 CLOAD 等价（零外部假设的翻译正确性）----
    {
        Model3D m = prestressBeam(false, e);
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1};
        ps.P = Pe; ps.e = e; ps.loss = 0.85;   // 带损失
        s.prestresses.push_back(ps);
        m.stages = {s};
        const auto ra = solveModel3DStages(m);

        Model3D hand = prestressBeam(false, e);
        Model3D::Stage3D hs; hs.id = 1; hs.activate = {1};
        const double Pf = Pe * 0.85;
        hs.loads.push_back({1, 1,  Pf}); hs.loads.push_back({2, 1, -Pf});
        hs.loads.push_back({1, 5,  Pf * e}); hs.loads.push_back({2, 5, -Pf * e});
        hand.stages = {hs};
        const auto rb = solveModel3DStages(hand);

        double dmax = 0.0;
        for (std::size_t k = 0; k < ra[0].U.size() && k < rb[0].U.size(); ++k)
            dmax = std::max(dmax, std::abs(ra[0].U[k] - rb[0].U[k]));
        check("PRESTRESS == 手工等效 CLOAD（含 loss=0.85）", dmax, 0.0, 1e-12);
    }

    // ---- 判据 3：偏心弯矩的方向与大小（悬臂梁，筋在下缘）----
    // 这里锁的是"偏心弯矩算对了"，不是"上拱"。直线筋（常偏心）**不产生上拱**：
    // 它在锚固端只给一对偏心弯矩，筋在下缘（e<0）时，自由端锚固力作用在
    // 形心下方、方向指向固结端，产生的绕 y 弯矩使悬臂自由端**下挠**。
    // 上拱来自曲线筋（s≠0）的跨内反向均布力 q = −8Pe·s/L²（s 为矢高），
    // 已由 [26] 单独测试（闭式解 −Pe·s·L²/(12EI)，见 fem_3d.hpp 与
    // input_format_3d.md）。本判据只用直线筋（s=0），把"直线筋"当"上拱"
    // 用是错的。
    {
        Model3D m = prestressBeam(true, e);
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1};
        ps.P = Pe; ps.e = e; ps.loss = 1.0;
        s.prestresses.push_back(ps);
        m.stages = {s};
        const auto rs = solveModel3DStages(m);
        const int uz = rs[0].dm.safeDof(2, 2);
        // 自由端弯矩 = Pe·(−e) 绕 +y（+y 正转使 +z 转向 +x，即自由端向下），
        // 故自由端挠度 uz = −Pe·L²/(4EI)，闭式解。
        check("自由端挠度 uz = −Pe·L²/(4EI)（直线筋下缘）",
              rs[0].U[uz], -Pe * 100.0 / (4.0 * 2e11 * 0.01), 1e-9);
        check("方向：筋在下缘 → 自由端下挠（非上拱）", rs[0].U[uz] < 0 ? 1.0 : 0.0, 1.0);
    }

    // ---- 负例：编错了必须当场报错 ----
    auto expectThrow = [](const std::string& name, const Model3D& mm) {
        bool threw = false;
        try { solveModel3DStages(mm); } catch (const std::exception&) { threw = true; }
        check(name, threw ? 1.0 : 0.0, 1.0);
    };
    {   // 指向非梁单元
        Model3D bad = prestressBeam(false, e);
        bad.elements[0].type = "TRUSS";
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1}; ps.P = Pe; ps.e = e;
        s.prestresses.push_back(ps); bad.stages = {s};
        expectThrow("PRESTRESS 指向非梁单元 → 报错", bad);
    }
    {   // P ≤ 0
        Model3D bad = prestressBeam(false, e);
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1}; ps.P = 0.0; ps.e = e;
        s.prestresses.push_back(ps); bad.stages = {s};
        expectThrow("PRESTRESS 张拉力 ≤ 0 → 报错", bad);
    }
    {   // 未激活单元
        Model3D bad = prestressBeam(false, e);
        Model3D::Stage3D s; s.id = 1;                       // 没 ACTIVE
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1}; ps.P = Pe; ps.e = e;
        s.prestresses.push_back(ps); bad.stages = {s};
        expectThrow("PRESTRESS 指向本阶段未激活单元 → 报错", bad);
    }
    {   // loss 越界
        Model3D bad = prestressBeam(false, e);
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1}; ps.P = Pe; ps.e = e;
        ps.loss = 1.5;
        s.prestresses.push_back(ps); bad.stages = {s};
        expectThrow("PRESTRESS 的 LOSS > 1 → 报错", bad);
    }
    {   // 不连续单元链（两条不接的梁）
        Model3D bad;
        bad.nodes[1] = Vec3(0, 0, 0); bad.nodes[2] = Vec3(10, 0, 0);
        bad.nodes[3] = Vec3(20, 0, 0); bad.nodes[4] = Vec3(30, 0, 0);
        Element3D b1; b1.id = 1; b1.type = "BEAM"; b1.E = 2e11; b1.A = 0.01;
        b1.Iy = b1.Iz = 0.01; b1.J = 1e-4; b1.G = 8e10; b1.n1 = 1; b1.n2 = 2;
        Element3D b2 = b1; b2.id = 2; b2.n1 = 3; b2.n2 = 4;   // 与 b1 不相接
        bad.elements = {b1, b2};
        for (int d = 1; d <= 6; ++d) bad.constraints.push_back({1, d, 0.0});
        bad.constraints.push_back({4, 2, 0.0}); bad.constraints.push_back({4, 3, 0.0});
        Model3D::Stage3D s; s.id = 1; s.activate = {1, 2};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1, 2}; ps.P = Pe; ps.e = e;
        s.prestresses.push_back(ps); bad.stages = {s};
        expectThrow("PRESTRESS 单元链不连续 → 报错", bad);
    }
}

// 3 节点 2 单元简支梁（节点 1—2—3，单元 1—2），用于曲线筋上拱闭式解。
Model3D curvedBeam() {
    Model3D m;
    m.nodes[1] = Vec3(0.0, 0.0, 0.0);
    m.nodes[2] = Vec3(5.0, 0.0, 0.0);
    m.nodes[3] = Vec3(10.0, 0.0, 0.0);
    Element3D b;
    b.type = "BEAM"; b.E = 2.0e11; b.A = 0.01;
    b.Iy = b.Iz = 0.01; b.J = 1e-4; b.G = 8.0e10;
    b.id = 1; b.n1 = 1; b.n2 = 2; m.elements.push_back(b);
    b.id = 2; b.n1 = 2; b.n2 = 3; m.elements.push_back(b);
    // 简支：node1 轴向固定 + 竖向约束，node3 竖向约束，跨中 node2 只锁面外。
    m.constraints.push_back({1,1,0.0}); m.constraints.push_back({1,2,0.0});
    m.constraints.push_back({1,3,0.0}); m.constraints.push_back({1,4,0.0});
    m.constraints.push_back({1,6,0.0});
    m.constraints.push_back({3,2,0.0}); m.constraints.push_back({3,3,0.0});
    m.constraints.push_back({3,4,0.0}); m.constraints.push_back({3,6,0.0});
    m.constraints.push_back({2,2,0.0}); m.constraints.push_back({2,4,0.0});
    m.constraints.push_back({2,6,0.0});
    return m;
}

void test3DStageCurvedPrestress() {
    std::printf("\n[26] 施工阶段曲线筋（抛物线，上拱 = 跨内反向均布力）\n");
    const double Pe = 1.0e6, s = -0.3, L = 10.0;
    const double E = 2e11, I = 0.01;

    // ---- 判据 1：跨中上拱闭式解 ----
    // 端部偏心 e=0、矢高 s<0（跨中筋更低）。等效竖向力：中间节点 −4Pe·s/L（向
    // 上）；两端锚固竖向力与均布半跨分量落在支座节点，不产生挠度。
    // 跨中上拱 = F·L³/(48EI) = −Pe·s·L²/(12EI)。
    {
        Model3D m = curvedBeam();
        Model3D::Stage3D st; st.id = 1; st.activate = {1, 2};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1, 2};
        ps.P = Pe; ps.e = 0.0; ps.s = s; ps.loss = 1.0;
        st.prestresses.push_back(ps);
        m.stages = {st};
        const auto rs = solveModel3DStages(m);
        const int uz = rs[0].dm.safeDof(2, 2);
        const double want = -Pe * s * L * L / (12.0 * E * I);   // > 0，向上
        check("跨中上拱 = −Pe·s·L²/(12EI)", rs[0].U[uz], want, 1e-9);
        check("方向：s<0 → 跨中上拱（uz>0）", rs[0].U[uz] > 0 ? 1.0 : 0.0, 1.0);
    }

    // ---- 判据 2：曲线筋 == 手工 CLOAD 逐位等价（带端偏心 + loss）----
    {
        Model3D m = curvedBeam();
        Model3D::Stage3D st; st.id = 1; st.activate = {1, 2};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1, 2};
        ps.P = Pe; ps.e = 0.1; ps.s = s; ps.loss = 0.8;
        st.prestresses.push_back(ps);
        m.stages = {st};
        const auto ra = solveModel3DStages(m);

        Model3D hand = curvedBeam();
        Model3D::Stage3D hs; hs.id = 1; hs.activate = {1, 2};
        const double Pf = Pe * 0.8, e = 0.1;
        const double qz = -8.0 * Pf * s / (L * L);   // 跨内均布
        const double tz = 4.0 * Pf * s / L;          // 锚固切线竖向力（两端同向）
        hs.loads.push_back({1, 1,  Pf}); hs.loads.push_back({3, 1, -Pf});
        hs.loads.push_back({1, 5,  Pf * e}); hs.loads.push_back({3, 5, -Pf * e});
        hs.loads.push_back({1, 3, tz}); hs.loads.push_back({3, 3, tz});
        hs.loads.push_back({1, 3, qz * 2.5});        // 均布节点化（首尾各半跨 2.5）
        hs.loads.push_back({2, 3, qz * 5.0});        // 中间节点全跨 5.0
        hs.loads.push_back({3, 3, qz * 2.5});
        hand.stages = {hs};
        const auto rb = solveModel3DStages(hand);

        double dmax = 0.0;
        for (std::size_t k = 0; k < ra[0].U.size() && k < rb[0].U.size(); ++k)
            dmax = std::max(dmax, std::abs(ra[0].U[k] - rb[0].U[k]));
        check("曲线筋 == 手工等效 CLOAD（含端偏心 + loss）", dmax, 0.0, 1e-12);
    }

    // ---- 判据 3：s=0 退化为直线筋（轴压 + 端弯矩）----
    {
        Model3D m = curvedBeam();
        Model3D::Stage3D st; st.id = 1; st.activate = {1, 2};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1, 2};
        ps.P = Pe; ps.e = -0.5; ps.s = 0.0; ps.loss = 1.0;
        st.prestresses.push_back(ps);
        m.stages = {st};
        const auto ra = solveModel3DStages(m);

        Model3D hand = curvedBeam();
        Model3D::Stage3D hs; hs.id = 1; hs.activate = {1, 2};
        hs.loads.push_back({1, 1,  Pe}); hs.loads.push_back({3, 1, -Pe});
        hs.loads.push_back({1, 5,  Pe * (-0.5)}); hs.loads.push_back({3, 5, -Pe * (-0.5)});
        hand.stages = {hs};
        const auto rb = solveModel3DStages(hand);
        double dmax = 0.0;
        for (std::size_t k = 0; k < ra[0].U.size() && k < rb[0].U.size(); ++k)
            dmax = std::max(dmax, std::abs(ra[0].U[k] - rb[0].U[k]));
        check("s=0 退化为直线筋（轴压 + 端弯矩）", dmax, 0.0, 1e-12);
    }

    // ---- 负例：曲线筋链不共线 → 报错 ----
    {
        Model3D bad = curvedBeam();
        bad.nodes[2] = Vec3(5.0, 0.0, 1.0);          // 中间节点抬高，成折线
        Model3D::Stage3D st; st.id = 1; st.activate = {1, 2};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1, 2};
        ps.P = Pe; ps.e = 0.0; ps.s = s; ps.loss = 1.0;
        st.prestresses.push_back(ps);
        bad.stages = {st};
        bool threw = false;
        try { solveModel3DStages(bad); } catch (const std::exception&) { threw = true; }
        check("曲线筋链不共线 → 报错", threw ? 1.0 : 0.0, 1.0);
    }
    // ---- 直线筋（s=0）链不共线不报错（保持旧的首尾连线近似）----
    {
        Model3D ok = curvedBeam();
        ok.nodes[2] = Vec3(5.0, 0.0, 1.0);
        Model3D::Stage3D st; st.id = 1; st.activate = {1, 2};
        Model3D::Prestress3D ps; ps.id = 1; ps.elems = {1, 2};
        ps.P = Pe; ps.e = -0.5; ps.s = 0.0; ps.loss = 1.0;
        st.prestresses.push_back(ps);
        ok.stages = {st};
        bool threw = false;
        try { solveModel3DStages(ok); } catch (const std::exception&) { threw = true; }
        check("直线筋链不共线 → 不报错（首尾连线近似）", threw ? 0.0 : 1.0, 1.0);
    }

    // ---- 关键字 / 位置两种写法的文本解析 ----
    {
        const std::string p = "_tmp_curved_ps.dat";
        {
            std::ofstream f(p);
            f << "*STAGE\n"
              << "1 PRESTRESS=1-2:P=1000000:E=0:S=-0.3\n"
              << "2 PRESTRESS=1-2:1000000:-0.5:0.85\n"
              << "*END\n";
        }
        Model3D m = readModel3D(p);
        std::remove(p.c_str());
        check("阶段数", static_cast<double>(m.stages.size()), 2.0);
        const auto& a = m.stages[0].prestresses[0];
        const auto& b = m.stages[1].prestresses[0];
        check("关键字模式解析 S/P/E",
              (a.s == -0.3 && a.P == 1000000.0 && a.e == 0.0 && a.loss == 1.0)
                  ? 1.0 : 0.0, 1.0);
        check("关键字模式解析 elems 范围",
              (a.elems.size() == 2 && a.elems[0] == 1 && a.elems[1] == 2)
                  ? 1.0 : 0.0, 1.0);
        check("位置模式（旧格式）向后兼容",
              (b.s == 0.0 && b.P == 1000000.0 && b.e == -0.5 && b.loss == 0.85)
                  ? 1.0 : 0.0, 1.0);
    }
}

void test3DStagePrestressLifecycle() {
    std::printf("\n[28] 3D 施工阶段预应力放张/重新激活（PRESTRESS_OFF/ON）\n");
    auto throws = [](const auto& fn) {
        try { fn(); return false; }
        catch (const std::exception&) { return true; }
    };
    auto closeTo = [](double a, double b, double tol) {
        return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
    };
    auto forceOf = [](const std::vector<BeamEndForces3D>& fs, int elem, int end) {
        for (const auto& f : fs)
            if (f.elem == elem && f.end == end) return f;
        return BeamEndForces3D{};
    };

    const double Pe = 1.0e6, e = -0.5;
    // 悬臂梁直线束：张拉 → 放张 → 重新激活。程序化构造故意让 ps.id=0，
    // 验证求解按阶段内顺序规范为 1，并使释放荷载精确抵消初始等效荷载。
    {
        Model3D m = prestressBeam(true, e);
        Model3D::Stage3D s1; s1.id = 1; s1.activate = {1};
        Model3D::Prestress3D ps; // id 保持默认 0
        ps.elems = {1}; ps.P = Pe; ps.e = e; ps.loss = 1.0;
        s1.prestresses.push_back(ps);
        Model3D::Stage3D s2; s2.id = 2; s2.prestressRelease = {{1, 1}};
        Model3D::Stage3D s3; s3.id = 3; s3.prestressReactivate = {{1, 1}};
        m.stages = {s1, s2, s3};
        const auto rs = solveModel3DStages(m);
        check("3D 生命周期·三阶段均返回结果", static_cast<double>(rs.size()), 3.0, 0.0);
        check("3D 生命周期·程序化束号按序规范为 1",
              rs[0].prestressForces.size() == 1
                  && rs[0].prestressForces[0].first == 1 ? 1.0 : 0.0, 1.0, 0.0);
        const int uz = rs[0].dm.safeDof(2, 2);
        const double u1 = rs[0].U[uz];
        check("3D 生命周期·首阶段悬臂端下挠闭式",
              u1, -Pe * 100.0 / (4.0 * 2e11 * 0.01), 1e-9);
        check("3D 生命周期·放张增量精确反向", rs[1].U[uz], -u1, 1e-9);
        check("3D 生命周期·重新激活增量恢复", rs[2].U[uz], u1, 1e-9);
        const auto f1 = compute3DFinalStageBeamForces(m, {rs[0]});
        const auto f2 = compute3DFinalStageBeamForces(m, {rs[0], rs[1]});
        const auto f3 = compute3DFinalStageBeamForces(m, {rs[0], rs[1], rs[2]});
        const auto a1 = forceOf(f1, 1, 1), a2 = forceOf(f2, 1, 1), a3 = forceOf(f3, 1, 1);
        check("3D 生命周期·首阶段轴压", a1.N, -Pe, 1e-9);
        check("3D 生命周期·放张后累计轴力为零", a2.N, 0.0, 1e-9);
        check("3D 生命周期·放张后累计弯矩为零", a2.My, 0.0, 1e-9);
        check("3D 生命周期·重新激活后轴压恢复", a3.N, -Pe, 1e-9);
        check("3D 生命周期·重新激活后弯矩恢复", a3.My, a1.My, 1e-9);
    }

    // 曲线筋（直线链 + 矢高）：均布等效荷载同样可放张/重新激活。
    {
        const double sag = -0.3, L = 10.0;
        Model3D m = curvedBeam();
        Model3D::Stage3D s1; s1.id = 1; s1.activate = {1, 2};
        Model3D::Prestress3D ps;
        ps.elems = {1, 2}; ps.P = Pe; ps.e = 0.0; ps.s = sag; ps.loss = 1.0;
        s1.prestresses.push_back(ps);
        Model3D::Stage3D s2; s2.id = 2; s2.prestressRelease = {{1, 1}};
        Model3D::Stage3D s3; s3.id = 3; s3.prestressReactivate = {{1, 1}};
        m.stages = {s1, s2, s3};
        const auto rs = solveModel3DStages(m);
        const int uz = rs[0].dm.safeDof(2, 2);
        const double want = -Pe * sag * L * L / (12.0 * 2e11 * 0.01);
        check("3D 生命周期·曲线束首阶段上拱闭式", rs[0].U[uz], want, 1e-9);
        check("3D 生命周期·曲线束放张增量反向", rs[1].U[uz], -want, 1e-9);
        check("3D 生命周期·曲线束重新激活恢复", rs[2].U[uz], want, 1e-9);
        const auto f2 = compute3DFinalStageBeamForces(m, {rs[0], rs[1]});
        double maxF = 0.0;
        for (const auto& f : f2)
            maxF = std::max({maxF, std::abs(f.N), std::abs(f.Vy), std::abs(f.Vz),
                             std::abs(f.T), std::abs(f.My), std::abs(f.Mz)});
        check("3D 生命周期·曲线束放张后累计六分量归零", maxF, 0.0, 1e-8);
        const auto f3 = compute3DFinalStageBeamForces(m, rs);
        const auto z = forceOf(f2, 1, 1), a = forceOf(f3, 1, 1), b = forceOf(
            compute3DFinalStageBeamForces(m, {rs[0]}), 1, 1);
        check("3D 生命周期·曲线束重新激活恢复阶段内力",
              closeTo(a.My, b.My, 1e-9) && closeTo(a.N, b.N, 1e-9) ? 1.0 : 0.0,
              1.0, 0.0);
        (void)z;
    }

    // .dat 往返解析并求解。
    {
        // 逐节点 PROFILE：放张/重新激活沿用同一组逐节点荷载，累计六分量归零后恢复。
        Model3D m = curvedBeam();
        Model3D::Stage3D s1; s1.id = 1; s1.activate = {1, 2};
        Model3D::Prestress3D ps;
        ps.elems = {1, 2}; ps.P = Pe; ps.loss = 1.0;
        ps.profile = {0.0, -0.3, 0.0};
        s1.prestresses.push_back(ps);
        Model3D::Stage3D s2; s2.id = 2; s2.prestressRelease = {{1, 1}};
        Model3D::Stage3D s3; s3.id = 3; s3.prestressReactivate = {{1, 1}};
        m.stages = {s1, s2, s3};
        const auto rs = solveModel3DStages(m);
        const int uz = rs[0].dm.safeDof(2, 2);
        const double u1 = rs[0].U[uz];
        check("3D PROFILE 生命周期三阶段均返回结果",
              static_cast<double>(rs.size()), 3.0, 0.0);
        check("3D PROFILE 生命周期张拉阶段产生非零上拱",
              std::abs(u1) > 1e-7 ? 1.0 : 0.0, 1.0, 0.0);
        check("3D PROFILE 生命周期放张增量精确反向", rs[1].U[uz], -u1, 1e-9);
        check("3D PROFILE 生命周期重新激活恢复位移", rs[2].U[uz], u1, 1e-9);
        const auto f2 = compute3DFinalStageBeamForces(m, {rs[0], rs[1]});
        double maxF = 0.0;
        for (const auto& f : f2)
            maxF = std::max({maxF, std::abs(f.N), std::abs(f.Vy), std::abs(f.Vz),
                             std::abs(f.T), std::abs(f.My), std::abs(f.Mz)});
        check("3D PROFILE 生命周期放张后累计六分量归零", maxF, 0.0, 1e-8);
        const auto f3 = compute3DFinalStageBeamForces(m, rs);
        const auto f1 = compute3DFinalStageBeamForces(m, {rs[0]});
        bool restored = true;
        for (const auto& f : f3) {
            const auto a = forceOf(f1, f.elem, f.end);
            restored = restored && closeTo(f.N, a.N, 1e-9)
                && closeTo(f.My, a.My, 1e-9) && closeTo(f.Vz, a.Vz, 1e-9);
        }
        check("3D PROFILE 生命周期重新激活恢复阶段内力",
              restored ? 1.0 : 0.0, 1.0, 0.0);
    }

    // .dat 往返解析并求解。
    {
        const std::string p = "_tmp_stage_ps_lifecycle.dat";
        {
            std::ofstream f(p);
            f << "*NODE\n1 0 0 0\n2 10 0 0\n"
              << "*ET\n1 BEAM\n*MP\n1 E=2e11\n"
              << "*R\n1 A=0.01 IY=0.01 IZ=0.01 J=1e-4 G=8e10\n"
              << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
              << "*BOUNDARY\n1 1-6 0\n"
              << "*STAGE\n"
              << "1 ACTIVE=1 PRESTRESS=1:P=1000000:E=-0.5:LOSS=0.85\n"
              << "2 PRESTRESS_OFF=1:1\n"
              << "3 PRESTRESS_ON=1:1\n*END\n";
        }
        Model3D m = readModel3D(p);
        std::remove(p.c_str());
        check("3D 生命周期·.dat 解析引用",
              m.stages.size() == 3
                  && m.stages[1].prestressRelease.size() == 1
                  && m.stages[1].prestressRelease[0] == std::make_pair(1, 1)
                  && m.stages[2].prestressReactivate.size() == 1
                  && m.stages[2].prestressReactivate[0] == std::make_pair(1, 1)
                  ? 1.0 : 0.0, 1.0, 0.0);
        const auto rs = solveModel3DStages(m);
        const auto f1 = forceOf(compute3DFinalStageBeamForces(m, {rs[0]}), 1, 1);
        const auto f2 = forceOf(compute3DFinalStageBeamForces(m, {rs[0], rs[1]}), 1, 1);
        const auto f3 = forceOf(compute3DFinalStageBeamForces(m, rs), 1, 1);
        check("3D 生命周期·.dat 往返放张/恢复轴力",
              closeTo(f1.N, -0.85e6, 1e-9) && closeTo(f2.N, 0.0, 1e-9)
                  && closeTo(f3.N, -0.85e6, 1e-9) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        const std::string p = "_tmp_stage_ps_profile_life.dat";
        {
            std::ofstream f(p);
            f << "*NODE\n1 0 0 0\n2 5 0 0\n3 10 0 0\n"
              << "*ET\n1 BEAM\n*MP\n1 E=2e11\n"
              << "*R\n1 A=0.01 IY=0.01 IZ=0.01 J=1e-4 G=8e10\n"
              << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
              << "*BOUNDARY\n1 1-6 0\n3 2 0\n"
              << "*STAGE\n"
              << "1 ACTIVE=1,2 PRESTRESS=1,2:P=1000000:PROFILE=0,-0.3,0:LOSS=1\n"
              << "2 PRESTRESS_OFF=1:1\n"
              << "3 PRESTRESS_ON=1:1\n*END\n";
        }
        Model3D mp = readModel3D(p);
        std::remove(p.c_str());
        const auto rp = solveModel3DStages(mp);
        double maxF = 0.0;
        for (const auto& f : compute3DFinalStageBeamForces(mp, {rp[0], rp[1]}))
            maxF = std::max({maxF, std::abs(f.N), std::abs(f.Vy), std::abs(f.Vz),
                             std::abs(f.T), std::abs(f.My), std::abs(f.Mz)});
        const int uzp = rp[0].dm.safeDof(2, 2);
        const double u1p = rp[0].U[uzp];
        const double restoreErr = std::abs(rp[2].U[uzp] - u1p);
        check("3D .dat 解析 PROFILE + 生命周期并同解",
              mp.stages.size() == 3 && rp.size() == 3
                  && std::abs(u1p) > 1e-7 && maxF < 1e-8
                  && restoreErr < 1e-9
                  ? 1.0 : 0.0, 1.0, 0.0);
    }

    auto twoStage = [&]() {
        Model3D m = prestressBeam(true, e);
        Model3D::Stage3D a; a.id = 1; a.activate = {1};
        Model3D::Prestress3D ps; ps.elems = {1}; ps.P = Pe; ps.e = e; ps.loss = 1.0;
        a.prestresses.push_back(ps);
        Model3D::Stage3D b; b.id = 2;
        m.stages = {a, b};
        return m;
    };
    {
        Model3D bad = twoStage(); bad.stages[1].prestressRelease = {{2, 1}};
        check("3D 生命周期·未来/同阶段引用报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage(); bad.stages[1].prestressRelease = {{1, 2}};
        check("3D 生命周期·不存在束号报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage(); bad.stages[1].prestressRelease = {{1, 1}, {1, 1}};
        check("3D 生命周期·同阶段重复引用报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage();
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.stages[1].prestressReactivate = {{1, 1}};
        check("3D 生命周期·同阶段放张与激活冲突报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage();
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.stages[1].deactivate = {1};
        check("3D 生命周期·放张时束单元未激活报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage();
        bad.stages[1].prestressRelease = {{1, 1}};
        Model3D::Stage3D c; c.id = 3; c.prestressRelease = {{1, 1}};
        bad.stages.push_back(c);
        check("3D 生命周期·连续两次放张报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage(); bad.stages[1].prestressReactivate = {{1, 1}};
        check("3D 生命周期·未放张就重新激活报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D m = prestressBeam(true, 0.0);
        PrestressLossInput li;
        li.sigmaCon = 1395e6; li.Ep = 1.95e11; li.Ec = 3.45e10;
        li.fpk = 1860e6; li.tendonLength = 30.0; li.psi = 0.0;
        li.zeta = 0.3; li.sigmaPc6 = 8e6; li.rho = 0.005; li.rhoPs = 1.0;
        li.c2d = 1; li.finalEffective = 1; li.stageEvolve = 1;
        li.eps0 = 0.529e-3; li.phi0 = 2.0; li.cRh = 55.0; li.cH = 100.0;
        li.cT0 = 7.0; li.cTs = 3.0; li.cT = 100.0;
        m.prestressLosses[1] = li;
        Model3D::Stage3D a;
        a.id = 1; a.activate = {1}; a.time = 7.0;
        Model3D::Prestress3D ps;
        ps.elems = {1}; ps.P = Pe; ps.e = 0.0; ps.loss = 1.0; ps.lossRef = 1;
        a.prestresses.push_back(ps);
        Model3D::Stage3D b;
        b.id = 2; b.time = 100.0; b.prestressRelease = {{1, 1}};
        Model3D::Stage3D c;
        c.id = 3; c.time = 200.0; c.prestressReactivate = {{1, 1}};
        m.stages = {a, b, c};
        resolvePrestressLosses3D(m);
        const auto rs = solveModel3DStages(m);
        const double r100 = computePrestressLossesAtAge(li, 7.0, 100.0).sigmaPe
                          / li.sigmaCon;
        const double r200 = computePrestressLossesAtAge(li, 7.0, 200.0).sigmaPe
                          / li.sigmaCon;
        const auto f2 = forceOf(
            compute3DFinalStageBeamForces(m, {rs[0], rs[1]}), 1, 1);
        const auto f3 = forceOf(compute3DFinalStageBeamForces(m, rs), 1, 1);
        check("3D STAGEEVOL+生命周期·放张后累计轴力归零",
              f2.N, 0.0, 1e-8);
        check("3D STAGEEVOL+生命周期·放张状态保留理论 Pe 且 inactive",
              rs[1].prestressStates.size() == 1
                  && !rs[1].prestressStates[0].active
                  && closeTo(rs[1].prestressStates[0].Pe, Pe * r100, 1e-9)
              ? 1.0 : 0.0, 1.0, 0.0);
        check("3D STAGEEVOL+生命周期·重新激活按 t=200 有效力恢复",
              f3.N, -Pe * r200, 1e-9);
        check("3D STAGEEVOL+生命周期·重新激活保持首次张拉 t0",
              rs[2].prestressStates.size() == 1
                  && rs[2].prestressStates[0].active
                  && rs[2].prestressStates[0].tensionStage == 1
                  && std::abs(rs[2].prestressStates[0].t0 - 7.0) < 1e-12
                  && std::abs(rs[2].prestressStates[0].t - 200.0) < 1e-12
              ? 1.0 : 0.0, 1.0, 0.0);
        Model3D bad = m;
        bad.stages[1].time = 0.0;
        check("3D STAGEEVOL+生命周期·阶段缺 TIME 报错",
              throws([&] { solveModel3DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model3D bad = twoStage(); bad.stages[1].prestressRelease = {{1, 1}};
        check("3D 生命周期·倒拆明确拒绝",
              throws([&] { solveModel3DStagesBackward(bad); }) ? 1.0 : 0.0,
              1.0, 0.0);
    }
}

void test3DStagePrestressProfile() {
    std::printf("\n[29] 3D 阶段束逐节点 PROFILE 等效荷载\n");
    auto throws = [](const auto& fn) {
        try { fn(); return false; }
        catch (const std::exception&) { return true; }
    };
    const double Pe = 1.0e6, e0 = 0.2, e1 = -0.3;
    auto cantilever = []() {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(10.0, 0.0, 0.0);
        Element3D b;
        b.id = 1; b.type = "BEAM";
        b.E = 2.0e11; b.A = 0.01; b.Iy = b.Iz = 0.01;
        b.J = 1e-4; b.G = 8.0e10; b.n1 = 1; b.n2 = 2;
        m.elements.push_back(b);
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
        return m;
    };
    // 独立按线段端点力 Pe·u 与偏心 r×Pe·u 组装手工节点荷载，作为 oracle。
    const Vec3 p0(0.0, 0.0, e0), p1(10.0, 0.0, e1);
    const Vec3 dv = p1 - p0;
    const double len = dv.norm();
    const Vec3 u = dv / len;
    const Vec3 f = u * Pe;
    const Vec3 r0(0.0, 0.0, e0), r1(0.0, 0.0, e1);
    const Vec3 m0 = r0.cross(f), m1 = r1.cross(-f);

    Model3D prof = cantilever();
    Model3D::Stage3D sp;
    sp.id = 1; sp.activate = {1};
    Model3D::Prestress3D psp;
    psp.elems = {1}; psp.P = Pe; psp.loss = 1.0; psp.profile = {e0, e1};
    sp.prestresses.push_back(psp);
    prof.stages = {sp};

    Model3D man = cantilever();
    Model3D::Stage3D sm;
    sm.id = 1; sm.activate = {1};
    sm.loads = {
        {1, 1, f.x()}, {1, 2, f.y()}, {1, 3, f.z()},
        {1, 4, m0.x()}, {1, 5, m0.y()}, {1, 6, m0.z()},
        {2, 1, -f.x()}, {2, 2, -f.y()}, {2, 3, -f.z()},
        {2, 4, m1.x()}, {2, 5, m1.y()}, {2, 6, m1.z()},
    };
    man.stages = {sm};
    const auto rp = solveModel3DStages(prof);
    const auto rm = solveModel3DStages(man);
    double du = 0.0;
    for (std::size_t i = 0; i < rp[0].U.size() && i < rm[0].U.size(); ++i)
        du = std::max(du, std::abs(rp[0].U[i] - rm[0].U[i]));
    check("PROFILE 单单元两端偏心位移与手工节点荷载一致", du, 0.0, 1e-10);
    const auto fp = compute3DFinalStageBeamForces(prof, rp);
    const auto fm = compute3DFinalStageBeamForces(man, rm);
    double df = 0.0;
    for (std::size_t i = 0; i < fp.size() && i < fm.size(); ++i)
        df = std::max({df, std::abs(fp[i].N - fm[i].N),
                       std::abs(fp[i].Vy - fm[i].Vy),
                       std::abs(fp[i].Vz - fm[i].Vz),
                       std::abs(fp[i].T - fm[i].T),
                       std::abs(fp[i].My - fm[i].My),
                       std::abs(fp[i].Mz - fm[i].Mz)});
    check("PROFILE 单单元两端偏心梁端力与手工节点荷载一致", df, 0.0, 1e-7);

    // 常量 PROFILE 必须与旧 E= 路径逐位同口径。
    Model3D legacy = prestressBeam(true, -0.5);
    Model3D::Stage3D sl;
    sl.id = 1; sl.activate = {1};
    Model3D::Prestress3D psl;
    psl.elems = {1}; psl.P = Pe; psl.e = -0.5; psl.loss = 1.0;
    sl.prestresses.push_back(psl);
    legacy.stages = {sl};
    Model3D cp = prestressBeam(true, 0.0);
    Model3D::Stage3D sc;
    sc.id = 1; sc.activate = {1};
    Model3D::Prestress3D psc;
    psc.elems = {1}; psc.P = Pe; psc.loss = 1.0;
    psc.profile = {-0.5, -0.5};
    sc.prestresses.push_back(psc);
    cp.stages = {sc};
    const auto rle = solveModel3DStages(legacy);
    const auto rc = solveModel3DStages(cp);
    double dconst = 0.0;
    for (std::size_t i = 0; i < rle[0].U.size() && i < rc[0].U.size(); ++i)
        dconst = std::max(dconst, std::abs(rle[0].U[i] - rc[0].U[i]));
    check("常量 PROFILE 与旧 E= 位移一致", dconst, 0.0, 1e-12);

    // 单单元 EN 方向反号：PROFILE 必须按 n1->n2 读取，不能被 x 升序误反转。
    {
        Model3D rev;
        rev.nodes[1] = Vec3(10.0, 0.0, 0.0);
        rev.nodes[2] = Vec3(0.0, 0.0, 0.0);
        Element3D rb;
        rb.id = 1; rb.type = "BEAM";
        rb.E = 2.0e11; rb.A = 0.01; rb.Iy = rb.Iz = 0.01;
        rb.J = 1e-4; rb.G = 8.0e10; rb.n1 = 1; rb.n2 = 2;
        rev.elements.push_back(rb);
        for (int d = 1; d <= 6; ++d) rev.constraints.push_back({2, d, 0.0, 0.0});
        Model3D::Stage3D sr;
        sr.id = 1; sr.activate = {1};
        Model3D::Prestress3D psr;
        psr.elems = {1}; psr.P = Pe; psr.loss = 1.0;
        psr.profile = {e1, e0};   // n1(x=10)->e1，n2(x=0)->e0
        sr.prestresses.push_back(psr);
        rev.stages = {sr};
        const auto rr = solveModel3DStages(rev);
        double drev = 0.0;
        for (int k = 0; k < 6; ++k)
            drev = std::max(drev, std::abs(
                rr[0].U[rr[0].dm.safeDof(1, k)]
                - rp[0].U[rp[0].dm.safeDof(2, k)]));
        check("单单元反向 EN 的 PROFILE 按 n1->n2 与正向模型一致",
              drev, 0.0, 1e-10);
    }

    // 多单元非共线链：逐段节点力/力矩累加，不要求梁链共线。
    auto bent = []() {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(4.0, 0.4, 0.3);
        m.nodes[3] = Vec3(10.0, 1.0, 0.8);
        Element3D b1, b2;
        b1.id = 1; b1.type = "BEAM"; b1.E = 2.0e11; b1.A = 0.01;
        b1.Iy = b1.Iz = 0.01; b1.J = 1e-4; b1.G = 8.0e10; b1.n1 = 1; b1.n2 = 2;
        b2 = b1; b2.id = 2; b2.n1 = 3; b2.n2 = 2;   // 第二单元反向连接
        m.elements = {b1, b2};
        for (int d = 1; d <= 6; ++d) m.constraints.push_back({1, d, 0.0, 0.0});
        return m;
    };
    const std::vector<double> eprof{0.15, -0.25, 0.05};
    const std::array<int, 3> echain{1, 2, 3};
    Model3D bprof = bent();
    Model3D::Stage3D bsp; bsp.id = 1; bsp.activate = {1, 2};
    Model3D::Prestress3D bps; bps.elems = {1, 2}; bps.P = Pe;
    bps.loss = 1.0; bps.profile = eprof;
    bsp.prestresses.push_back(bps);
    bprof.stages = {bsp};
    std::map<int, std::array<double, 6>> bacc;
    auto badd = [&](int nd, const Vec3& fv, const Vec3& mv) {
        auto& a = bacc[nd];
        a[0] += fv.x(); a[1] += fv.y(); a[2] += fv.z();
        a[3] += mv.x(); a[4] += mv.y(); a[5] += mv.z();
    };
    for (std::size_t k = 0; k < 2; ++k) {
        const Vec3 bp = bprof.nodes.at(echain[k]) + Vec3(0, 0, eprof[k]);
        const Vec3 bq = bprof.nodes.at(echain[k + 1]) + Vec3(0, 0, eprof[k + 1]);
        const Vec3 d = bq - bp;
        const Vec3 fv = d / d.norm() * Pe;
        const Vec3 r0(0, 0, eprof[k]), r1(0, 0, eprof[k + 1]);
        badd(echain[k], fv, r0.cross(fv));
        badd(echain[k + 1], -fv, r1.cross(-fv));
    }
    Model3D bman = bent();
    Model3D::Stage3D bsm; bsm.id = 1; bsm.activate = {1, 2};
    for (const auto& [nd, vals] : bacc)
        for (int d = 0; d < 6; ++d)
            if (std::abs(vals[static_cast<std::size_t>(d)]) > 1e-18)
                bsm.loads.push_back({nd, d + 1, vals[static_cast<std::size_t>(d)]});
    bman.stages = {bsm};
    const auto rbp = solveModel3DStages(bprof);
    const auto rbm = solveModel3DStages(bman);
    double dbent = 0.0;
    for (std::size_t i = 0; i < rbp[0].U.size() && i < rbm[0].U.size(); ++i)
        dbent = std::max(dbent, std::abs(rbp[0].U[i] - rbm[0].U[i]));
    check("非共线多单元 PROFILE 位移与逐段手算节点荷载一致",
          dbent, 0.0, 1e-9);
    const auto bfp = compute3DFinalStageBeamForces(bprof, rbp);
    const auto bfm = compute3DFinalStageBeamForces(bman, rbm);
    double dbf = 0.0;
    for (std::size_t i = 0; i < bfp.size() && i < bfm.size(); ++i)
        dbf = std::max({dbf, std::abs(bfp[i].N - bfm[i].N),
                        std::abs(bfp[i].Vy - bfm[i].Vy),
                        std::abs(bfp[i].Vz - bfm[i].Vz),
                        std::abs(bfp[i].T - bfm[i].T),
                        std::abs(bfp[i].My - bfm[i].My),
                        std::abs(bfp[i].Mz - bfm[i].Mz)});
    check("非共线多单元 PROFILE 梁端力与手算节点荷载一致",
          dbf, 0.0, 1e-6);

    // 生命周期对 PROFILE 束同样按 ±Pe 精确卸载/恢复。
    {
        Model3D plife = prof;
        Model3D::Stage3D rel, on;
        rel.id = 2; rel.prestressRelease = {{1, 1}};
        on.id = 3; on.prestressReactivate = {{1, 1}};
        plife.stages.push_back(rel);
        plife.stages.push_back(on);
        const auto rl = solveModel3DStages(plife);
        double drel = 0.0, drec = 0.0;
        for (int k = 0; k < 6; ++k) {
            const int u1 = rl[0].dm.safeDof(2, k);
            // 线性阶段 U 是阶段增量：放张增量应为 −U1（累计归零），
            // 重新激活增量应恢复为 +U1。
            drel = std::max(drel, std::abs(rl[0].U[u1] + rl[1].U[u1]));
            drec = std::max(drec, std::abs(rl[2].U[u1] - rl[0].U[u1]));
        }
        check("PROFILE 生命周期放张归零、重新激活恢复",
              rl.size() == 3 ? std::max(drel, drec) : 99.0, 0.0, 1e-12);
    }

    // 输入解析与负例。
    const std::string path = "_tmp_stage_profile3d.dat";
    {
        std::ofstream f(path);
        f << "*NODE\n1 0 0 0\n2 10 0 0\n*ET\n1 BEAM\n*MP\n1 E=2e11\n"
          << "*R\n1 A=0.01 IY=0.01 IZ=0.01 J=1e-4 G=8e10\n"
          << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*BOUNDARY\n1 1-6 0\n"
          << "*STAGE\n1 ACTIVE=1 PRESTRESS=1:P=1000000:PROFILE=0.2,-0.3\n*END\n";
    }
    Model3D parsed = readModel3D(path);
    std::remove(path.c_str());
    check(".dat 解析 PRESTRESS PROFILE 逐节点偏心",
          parsed.stages.size() == 1 && parsed.stages[0].prestresses.size() == 1
              && parsed.stages[0].prestresses[0].profile.size() == 2
              && std::abs(parsed.stages[0].prestresses[0].profile[0] - 0.2) < 1e-12
              && std::abs(parsed.stages[0].prestresses[0].profile[1] + 0.3) < 1e-12
              ? 1.0 : 0.0, 1.0, 0.0);
    auto writePsDat = [&](const std::string& psSpec, bool withLossTable = false) {
        std::ofstream f(path);
        f << "*NODE\n1 0 0 0\n2 10 0 0\n*ET\n1 BEAM\n*MP\n1 E=2e11\n"
          << "*R\n1 A=0.01 IY=0.01 IZ=0.01 J=1e-4 G=8e10\n"
          << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*BOUNDARY\n1 1-6 0\n";
        if (withLossTable)
            f << "*PRESTRESS_LOSS\n"
              << "1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 "
              << "MU=0.25 K=0.0015 THETA=0.2 X=10 DELTA_L=0.006 L=10 "
              << "T1=15 T2=35 SIGMA_PC4=8e6 SIGMA_PC6=8e6 PSI=1.0 ZETA=0.3 "
              << "ECS=2e-4 PHI=2.0 RHO=0.005 RHOPS=1.0 POST=1\n";
        f << "*STAGE\n1 ACTIVE=1 PRESTRESS=" << psSpec << "\n*END\n";
    };
    writePsDat("1:P=1000000:PROFILE=0.2,-0.3:LOSS=0.85");
    Model3D parsedLoss = readModel3D(path);
    check(".dat PROFILE 与 LOSS= 可组合解析",
          parsedLoss.stages.size() == 1
              && parsedLoss.stages[0].prestresses.size() == 1
              && std::abs(parsedLoss.stages[0].prestresses[0].loss - 0.85) < 1e-12
              ? 1.0 : 0.0, 1.0, 0.0);
    writePsDat("1:P=1000000:PROFILE=0.2,-0.3:LOSSREF=1", true);
    Model3D parsedRef = readModel3D(path);
    check(".dat PROFILE 与 LOSSREF= 可组合解析",
          parsedRef.stages.size() == 1
              && parsedRef.stages[0].prestresses.size() == 1
              && parsedRef.stages[0].prestresses[0].lossRef == 1
              ? 1.0 : 0.0, 1.0, 0.0);
    const std::vector<std::string> badSpecs = {
        "1:P=1000000:E=0:PROFILE=0.2,-0.3",
        "1:P=1000000:S=0:PROFILE=0.2,-0.3",
        "1:PROFILE=0.2,-0.3",
        "1:P=1000000:PROFILE=0.2,-0.3:PROFILE=0.1,0.1",
        "1:P=1000000:PROFILE=0.2,-0.3,",
        "1:P=1000000:PROFILE=0.2,0.3,0.4",
    };
    bool badSpecsThrew = true;
    for (const auto& spec : badSpecs) {
        writePsDat(spec);
        if (!throws([&] { Model3D bad = readModel3D(path); }))
            badSpecsThrew = false;
    }
    check("PROFILE 冲突/缺 P/重复/空值/点数错误均在解析期拒绝",
          badSpecsThrew ? 1.0 : 0.0, 1.0, 0.0);
    std::remove(path.c_str());
    {
        std::ofstream f(path);
        f << "*NODE\n1 0 0 0\n2 10 0 0\n*ET\n1 BEAM\n*MP\n1 E=2e11\n"
          << "*R\n1 A=0.01 IY=0.01 IZ=0.01 J=1e-4 G=8e10\n"
          << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*BOUNDARY\n1 1-6 0\n"
          << "*STAGE\n1 ACTIVE=1 PRESTRESS=1:P=1000000:E=0:PROFILE=0.2,-0.3\n*END\n";
    }
    check("PROFILE 与 E/S 混用显式报错",
          throws([&] { Model3D bad = readModel3D(path); }) ? 1.0 : 0.0, 1.0, 0.0);
    std::remove(path.c_str());
    Model3D badLen = prof;
    badLen.stages[0].prestresses[0].profile = {0.2};
    check("PROFILE 点数不等于链节点数显式报错",
          throws([&] { (void)solveModel3DStages(badLen); }) ? 1.0 : 0.0, 1.0, 0.0);
    Model3D dupElem = prof;
    dupElem.stages[0].prestresses[0].elems = {1, 1};
    dupElem.stages[0].prestresses[0].profile = {0.2, 0.0, -0.3};
    check("PROFILE 重复 ELEM 显式报错",
          throws([&] { (void)solveModel3DStages(dupElem); }) ? 1.0 : 0.0, 1.0, 0.0);
    Model3D gapElem = bprof;
    gapElem.stages[0].prestresses[0].elems = {1, 99};
    check("PROFILE 不连续/未激活 ELEM 显式报错",
          throws([&] { (void)solveModel3DStages(gapElem); }) ? 1.0 : 0.0, 1.0, 0.0);
}

void test3DBeamRelease() {
    std::printf("\n[30] 三维梁端释放（静力凝聚 / 线性阶段）\n");
    auto throws = [](const auto& fn) {
        try { fn(); return false; }
        catch (const std::exception&) { return true; }
    };
    const double L = 5.0, E = 2.0e11, A = 0.01, I = 1.0e-4;
    const double J = 1.0e-4, G = 8.0e10, P = 1.0e4, q = 1.0e3;
    auto makeBeam = [&](std::vector<int> r1, std::vector<int> r2, bool udl) {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(L, 0.0, 0.0);
        m.nodes[3] = Vec3(2.0 * L, 0.0, 0.0);
        Element3D b;
        b.id = 1; b.type = "BEAM";
        b.E = E; b.A = A; b.Iy = I; b.Iz = I; b.J = J; b.G = G;
        b.n1 = 1; b.n2 = 2; b.releases = std::move(r1);
        m.elements.push_back(b);
        b.id = 2; b.n1 = 2; b.n2 = 3; b.releases = std::move(r2);
        m.elements.push_back(b);
        for (int d = 1; d <= 6; ++d) {
            m.constraints.push_back({1, d, 0.0, 0.0});
            m.constraints.push_back({3, d, 0.0, 0.0});
        }
        if (udl)
            m.elemLoads = {{1, 1, "GZ", -q, -q}, {2, 2, "GZ", -q, -q}};
        else
            m.loads = {{2, 3, -P}};
        return m;
    };
    auto addStage = [&](Model3D m, bool udl) {
        Model3D::Stage3D s;
        s.id = 1; s.activate = {1, 2};
        if (!udl) s.loads = {{2, 3, -P}};
        m.stages = {s};
        return m;
    };

    // 无释放：两端固结梁跨中挠度 = −P(2L)^3/(192EI)。
    const Model3D fixed = makeBeam({}, {}, false);
    const Model3D hinge = makeBeam({10}, {4}, false);  // 1J MY + 2I MY
    const auto U0 = solveModel3D(fixed);
    const auto U1 = solveModel3D(hinge);
    const DofMap3D dm1 = buildDofMap3D(hinge);
    const int dz = dm1.safeDof(2, 2);
    const double uzFixed = U0[static_cast<std::size_t>(buildDofMap3D(fixed).safeDof(2, 2))];
    check("3D 无释放固结梁跨中挠度闭式解",
          uzFixed, -P * std::pow(2.0 * L, 3) / (192.0 * E * I), 1e-12);
    // 跨中两侧同时释放 MY → 两根悬臂共担 P，端挠度 = −P·L^3/(6EI)。
    check("3D 跨中内铰挠度 = −P·L^3/(6EI)",
          U1[static_cast<std::size_t>(dz)],
          -P * L * L * L / (6.0 * E * I), 1e-12);
    // 释放 MZ（另一弯曲平面）不影响全局 Z 向弯曲响应。
    const Model3D relMz = makeBeam({11}, {5}, false);
    const auto Umz = solveModel3D(relMz);
    check("3D 释放正交平面 MZ 不影响 Z 向挠度",
          Umz[static_cast<std::size_t>(dz)], uzFixed, 1e-12);
    // 真实阶段求解与静力求解同源；释放端杆端 My 必须为 0。
    const Model3D hingeStage = addStage(hinge, false);
    const auto sr = solveModel3DStages(hingeStage);
    check("3D 释放模型阶段位移与直接静力解一致",
          sr[0].U[static_cast<std::size_t>(sr[0].dm.safeDof(2, 2))],
          U1[static_cast<std::size_t>(dz)], 1e-12);
    const auto fs = compute3DFinalStageBeamForces(hingeStage, sr);
    double relMy = 0.0;
    bool got1J = false, got2I = false;
    for (const auto& f : fs) {
        if (f.elem == 1 && f.end == 2) { relMy = std::max(relMy, std::abs(f.My)); got1J = true; }
        if (f.elem == 2 && f.end == 1) { relMy = std::max(relMy, std::abs(f.My)); got2I = true; }
    }
    check("3D 释放端梁端弯矩 My 为零",
          got1J && got2I && relMy < 1e-7 ? 1.0 : 0.0, 1.0, 0.0);

    // 分布荷载走等效荷载凝聚：两根悬臂 UDL 端挠度 = −q·L^4/(8EI)。
    const Model3D udlHinge = makeBeam({10}, {4}, true);
    const Model3D udlFixed = makeBeam({}, {}, true);
    const auto Uu = solveModel3D(udlHinge);
    const auto Uf = solveModel3D(udlFixed);
    const int dzf = buildDofMap3D(udlFixed).safeDof(2, 2);
    check("3D 释放梁分布荷载端挠度 = −q·L^4/(8EI)",
          Uu[static_cast<std::size_t>(dz)],
          -q * std::pow(L, 4) / (8.0 * E * I), 1e-12);
    check("3D 无释放固结梁 UDL 跨中挠度 = −q·(2L)^4/(384EI)",
          Uf[static_cast<std::size_t>(dzf)],
          -q * std::pow(2.0 * L, 4) / (384.0 * E * I), 1e-12);

    // 解析边界与非法输入。
    const std::string path = "_tmp_release3d.dat";
    auto writeReleaseDat = [&](const std::string& releaseBody) {
        std::ofstream f(path);
        f << "*NODE\n1 0 0 0\n2 5 0 0\n3 10 0 0\n"
          << "*ET\n1 BEAM\n*MP\n1 E=2e11\n"
          << "*R\n1 A=0.01 IY=1e-4 IZ=1e-4 J=1e-4 G=8e10\n"
          << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
          << "*BOUNDARY\n1 1-6 0\n3 1-6 0\n*RELEASE\n" << releaseBody << "\n*END\n";
    };
    writeReleaseDat("1 J MY\n1 I T\n2 I MY");
    Model3D parsed = readModel3D(path);
    check("3D .dat 解析 RELEASE 端部/分量/区间",
          parsed.elements.size() == 2
              && parsed.elements[0].releases == std::vector<int>({3, 10})
              && parsed.elements[1].releases == std::vector<int>({4})
              ? 1.0 : 0.0, 1.0, 0.0);
    writeReleaseDat("1 J QUX");
    check("3D .dat 未知释放分量报错",
          throws([&] { Model3D bad = readModel3D(path); }) ? 1.0 : 0.0, 1.0, 0.0);
    writeReleaseDat("99 I MY");
    check("3D .dat 释放引用不存在单元报错",
          throws([&] { Model3D bad = readModel3D(path); }) ? 1.0 : 0.0, 1.0, 0.0);
    writeReleaseDat("1 X MY");
    check("3D .dat 释放端部非法报错",
          throws([&] { Model3D bad = readModel3D(path); }) ? 1.0 : 0.0, 1.0, 0.0);
    std::remove(path.c_str());

    Model3D badDof = makeBeam({12}, {}, false);
    check("3D 程序化释放自由度越界报错",
          throws([&] { (void)solveModel3D(badDof); }) ? 1.0 : 0.0, 1.0, 0.0);
    DofMap3D dmStiff;
    check("3D 非线性/稳定等高级共用刚度入口默认拒绝释放",
          throws([&] { (void)assembleStiffness3D(hinge, dmStiff); })
              ? 1.0 : 0.0, 1.0, 0.0);
    check("3D 模态/屈曲释放凝聚刚度入口可用",
          !throws([&] { (void)assembleStiffness3D(hinge, dmStiff, true); })
              ? 1.0 : 0.0, 1.0, 0.0);

    // 无释放模型的既有零刚度诊断不得被自动约束掩盖。
    {
        Model3D noRelZeroTorsion = makeBeam({}, {}, false);
        noRelZeroTorsion.elements[0].J = 0.0;
        noRelZeroTorsion.elements[1].J = 0.0;
        check("3D 无释放零扭转刚度仍按原诊断报错",
              throws([&] { (void)solveModel3D(noRelZeroTorsion); })
                  ? 1.0 : 0.0, 1.0, 0.0);
    }

    // 程序化 BEAM7 带释放必须显式拒绝，不能被静默忽略。
    {
        Model3D badBeam7;
        badBeam7.nodes[1] = Vec3(0.0, 0.0, 0.0);
        badBeam7.nodes[2] = Vec3(L, 0.0, 0.0);
        Element3D e7;
        e7.id = 1; e7.type = "BEAM7"; e7.E = E; e7.A = A;
        e7.Iy = I; e7.Iz = I; e7.J = J; e7.G = G; e7.Iw = 1.0e-6;
        e7.n1 = 1; e7.n2 = 2; e7.releases = {10};
        badBeam7.elements.push_back(e7);
        for (int d = 1; d <= 7; ++d) {
            badBeam7.constraints.push_back({1, d, 0.0, 0.0});
            badBeam7.constraints.push_back({2, d, 0.0, 0.0});
        }
        check("3D 程序化 BEAM7 带释放显式拒绝",
              throws([&] { (void)solveModel3D(badBeam7); })
                  ? 1.0 : 0.0, 1.0, 0.0);
    }

    // 收缩初应变 + 释放：端内力回扣必须使用凝聚后的收缩等效荷载。
    auto makeShrinkStage = [&](std::vector<int> rel) {
        Model3D m;
        m.nodes[1] = Vec3(0.0, 0.0, 0.0);
        m.nodes[2] = Vec3(L, 0.0, 0.0);
        Element3D b;
        b.id = 1; b.type = "BEAM"; b.E = E; b.A = A;
        b.Iy = I; b.Iz = I; b.J = J; b.G = G;
        b.n1 = 1; b.n2 = 2; b.releases = std::move(rel);
        m.elements.push_back(b);
        for (int d = 1; d <= 6; ++d)
            m.constraints.push_back({1, d, 0.0, 0.0});
        // 固定自由端轴向平动，使 N 释放后不留下零刚度平动自由度。
        m.constraints.push_back({2, 1, 0.0, 0.0});
        m.shrinkageEcs = 1.0e-4;
        Model3D::Stage3D s; s.id = 1; s.activate = {1};
        m.stages = {s};
        return m;
    };
    auto shrinkEndN = [&](const Model3D& sm, double& nI, double& nJ) {
        const auto srS = solveModel3DStages(sm);
        const auto fsS = compute3DFinalStageBeamForces(sm, srS);
        nI = nJ = 0.0;
        for (const auto& f : fsS) {
            if (f.end == 1) nI = f.N;
            if (f.end == 2) nJ = f.N;
        }
    };
    const double Psh = E * A * 1.0e-4;
    {
        double nI = 0.0, nJ = 0.0;
        shrinkEndN(makeShrinkStage({}), nI, nJ);
        check("3D 未释放梁收缩端轴力 i = +P", nI, Psh, 1e-9);
        check("3D 未释放梁收缩端轴力 j = +P", nJ, Psh, 1e-9);
    }
    {
        double nI = 0.0, nJ = 0.0;
        shrinkEndN(makeShrinkStage({10}), nI, nJ);  // J 端 MY 释放，轴力保留
        check("3D 释放 MY 后收缩端轴力仍为 +P",
              std::max(std::abs(nI), std::abs(nJ)), Psh, 1e-9);
    }
    {
        double nI = 0.0, nJ = 0.0;
        shrinkEndN(makeShrinkStage({6}), nI, nJ);   // J 端 N 释放
        check("3D 释放 N 后收缩端轴力为 0",
              std::max(std::abs(nI), std::abs(nJ)), 0.0, 1e-9);
    }

    // 三维释放模型 + 车道活载：显式 IMPACT 与模态自动冲击（含释放）
    // 均可正常运行内力包络与完整状态影响线。
    {
        Model3D liveRel = hingeStage;
        for (auto& e : liveRel.elements) e.dens = 2500.0;  // 自动冲击需要质量
        Model3D::Lane3D laneRel;
        laneRel.nodes = {1, 2, 3};
        laneRel.dof = 3;
        laneRel.q = -q;
        laneRel.p = -P;
        laneRel.impact = 1.25;
        laneRel.reduction = 1.0;
        laneRel.laneCount = 1;
        laneRel.eccentricity = 1.0;
        liveRel.lanes = {laneRel};

        LaneImpact3D impRel;
        const auto liveEnv = compute3DLiveBeamEnvelope(liveRel, &impRel);
        double relMy = 0.0, fixMy = 0.0;
        bool gotRel = false, gotFix = false;
        for (const auto& e : liveEnv) {
            if (e.elem == 1 && e.end == 2) {
                relMy = std::max(std::abs(e.MyMin), std::abs(e.MyMax));
                gotRel = true;
            }
            if (e.elem == 1 && e.end == 1) {
                fixMy = std::max(std::abs(e.MyMin), std::abs(e.MyMax));
                gotFix = true;
            }
        }
        check("3D 释放模型显式 IMPACT 活载包络可用且释放端 My=0",
              gotRel && gotFix && relMy < 1e-6 && fixMy > 1e-6 ? 1.0 : 0.0,
              1.0, 0.0);
        check("3D 释放模型显式 IMPACT 不触发自动冲击",
              !impRel.automatic && std::abs(impRel.factor - 1.0) < 1e-15
                  ? 1.0 : 0.0, 1.0, 0.0);

        const auto liveStates = compute3DLiveBeamStateInfluences(liveRel);
        double stateRelMy = 0.0, stateFixMy = 0.0;
        bool gotStateRel = false, gotStateFix = false;
        for (const auto& row : liveStates.influences) {
            if (row.elem == 1 && row.end == 2) {
                gotStateRel = true;
                for (double v : row.My) stateRelMy = std::max(stateRelMy, std::abs(v));
            }
            if (row.elem == 1 && row.end == 1) {
                gotStateFix = true;
                for (double v : row.My) stateFixMy = std::max(stateFixMy, std::abs(v));
            }
        }
        check("3D 释放模型显式 IMPACT 完整状态影响线可用",
              gotStateRel && gotStateFix && stateRelMy < 1e-7 && stateFixMy > 1e-9
                  ? 1.0 : 0.0, 1.0, 0.0);

        Model3D liveAuto = liveRel;
        liveAuto.lanes[0].impact = 1.0;
        LaneImpact3D impAuto;
        const auto autoEnv = compute3DLiveBeamEnvelope(liveAuto, &impAuto);
        double autoRelMy = 0.0, autoFixMy = 0.0;
        bool gotAutoRel = false, gotAutoFix = false;
        for (const auto& e : autoEnv) {
            if (e.elem == 1 && e.end == 2) {
                autoRelMy = std::max(std::abs(e.MyMin), std::abs(e.MyMax));
                gotAutoRel = true;
            }
            if (e.elem == 1 && e.end == 1) {
                autoFixMy = std::max(std::abs(e.MyMin), std::abs(e.MyMax));
                gotAutoFix = true;
            }
        }
        check("3D 释放模型模态自动冲击活载包络可用",
              impAuto.automatic && impAuto.factor > 1.0
                  && gotAutoRel && gotAutoFix
                  && autoRelMy < 1e-6 && autoFixMy > 1e-6 ? 1.0 : 0.0,
              1.0, 0.0);
        const auto autoStates = compute3DLiveBeamStateInfluences(liveAuto);
        check("3D 释放模型模态自动冲击完整状态影响线可用",
              !autoStates.influences.empty() && autoStates.lanes.size() == 1
                  && autoStates.lanes[0].impact > 1.0 ? 1.0 : 0.0,
              1.0, 0.0);

        Model3D liveNoMode = liveRel;
        for (const auto& kv : liveNoMode.nodes)
            for (int dof = 1; dof <= 6; ++dof)
                liveNoMode.constraints.push_back({kv.first, dof, 0.0, 0.0});
        liveNoMode.lanes[0].impact = 1.0;
        check("3D 释放模型无有效模态时自动冲击显式报错",
              throws([&] { (void)resolveLaneImpact3D(liveNoMode); })
                  ? 1.0 : 0.0,
              1.0, 0.0);
    }

    // 模态/屈曲释放凝聚：刚度 K、一致质量 M 与几何刚度 Kg 共用同一静力
    // 凝聚变换 C（Guyan 质量），并与无释放自由转角参考模型、闭式解对拍。
    {
        const double pi = std::acos(-1.0);
        const int ne = 12;
        const double Lb = 10.0, dxm = Lb / ne;
        const double Em = 2.0e11, Am = 0.01, Im = 1.0e-4;
        const double Jm = 1.0e-4, Gm = 8.0e10, dens = 7850.0;
        auto makeModalBeam = [&](bool released) {
            Model3D m;
            for (int i = 0; i <= ne; ++i)
                m.nodes[i + 1] = Vec3(i * dxm, 0.0, 0.0);
            for (int i = 0; i < ne; ++i) {
                Element3D e;
                e.id = i + 1; e.type = "BEAM";
                e.E = Em; e.A = Am; e.Iy = Im; e.Iz = Im;
                e.J = Jm; e.G = Gm; e.dens = dens;
                e.n1 = i + 1; e.n2 = i + 2;
                if (released && i == 0) e.releases = {4};        // I 端 My
                if (released && i == ne - 1) e.releases = {10};  // J 端 My
                m.elements.push_back(e);
            }
            // 隔离竖向弯曲（w, θy）：约束 u/v/θx/θz；两端 w 简支，θy 自由。
            for (int i = 1; i <= ne + 1; ++i) {
                m.constraints.push_back({i, 1, 0.0, 0.0});
                m.constraints.push_back({i, 2, 0.0, 0.0});
                m.constraints.push_back({i, 4, 0.0, 0.0});
                m.constraints.push_back({i, 6, 0.0, 0.0});
            }
            m.constraints.push_back({1, 3, 0.0, 0.0});
            m.constraints.push_back({ne + 1, 3, 0.0, 0.0});
            return m;
        };
        const Model3D modRef = makeModalBeam(false);
        const Model3D modRel = makeModalBeam(true);
        const ModalResult3D fRef = computeNaturalFrequencies3D(modRef, 3);
        const ModalResult3D fRel = computeNaturalFrequencies3D(modRel, 3);
        const double rhoA = dens * Am;
        double errRef = 0.0, errRel = 0.0, diffRel = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double n = static_cast<double>(k + 1);
            const double exact = n * n * pi / (2.0 * Lb * Lb)
                               * std::sqrt(Em * Im / rhoA);
            if (static_cast<int>(fRef.frequencies.size()) > k)
                errRef = std::max(errRef, std::abs(fRef.frequencies[k] - exact) / exact);
            if (static_cast<int>(fRel.frequencies.size()) > k) {
                errRel = std::max(errRel, std::abs(fRel.frequencies[k] - exact) / exact);
                if (static_cast<int>(fRef.frequencies.size()) > k)
                    diffRel = std::max(diffRel,
                        std::abs(fRel.frequencies[k] - fRef.frequencies[k]) / exact);
            }
        }
        check("3D 释放模型模态：简支梁前3阶逼近闭式频率",
              static_cast<int>(fRel.frequencies.size()) >= 3 && errRel < 0.01
                  ? 1.0 : 0.0, 1.0, 0.0);
        check("3D 释放模型模态与无释放简支参考一致",
              static_cast<int>(fRef.frequencies.size()) >= 3
                  && static_cast<int>(fRel.frequencies.size()) >= 3
                  && errRef < 0.01 && diffRel < 0.01 ? 1.0 : 0.0,
              1.0, 0.0);

        // 轴压柱屈曲：两端释放 My 的铰支柱 vs 无释放自由转角铰支参考。
        const double Pcol = 1.0e5;
        auto makeColumn = [&](bool released, bool fixedEnds) {
            Model3D m;
            for (int i = 0; i <= ne; ++i)
                m.nodes[i + 1] = Vec3(i * dxm, 0.0, 0.0);
            for (int i = 0; i < ne; ++i) {
                Element3D e;
                e.id = i + 1; e.type = "BEAM";
                e.E = Em; e.A = Am; e.Iy = Im; e.Iz = Im;
                e.J = Jm; e.G = Gm;
                e.n1 = i + 1; e.n2 = i + 2;
                if (released && i == 0) e.releases = {4};
                if (released && i == ne - 1) e.releases = {10};
                m.elements.push_back(e);
            }
            for (int i = 1; i <= ne + 1; ++i) {
                m.constraints.push_back({i, 2, 0.0, 0.0});   // v
                m.constraints.push_back({i, 4, 0.0, 0.0});   // θx
                m.constraints.push_back({i, 6, 0.0, 0.0});   // θz
            }
            m.constraints.push_back({1, 1, 0.0, 0.0});       // u 固定
            m.constraints.push_back({1, 3, 0.0, 0.0});       // w 固定
            m.constraints.push_back({ne + 1, 3, 0.0, 0.0});  // w 固定，u 受轴压
            if (fixedEnds) {
                m.constraints.push_back({1, 5, 0.0, 0.0});
                m.constraints.push_back({ne + 1, 5, 0.0, 0.0});
            }
            m.loads.push_back({ne + 1, 1, -Pcol});
            return m;
        };
        const double lamPinned = computeBucklingFactors3D(makeColumn(false, false), 1)[0];
        const double lamReleased = computeBucklingFactors3D(makeColumn(true, false), 1)[0];
        const double lamFixed = computeBucklingFactors3D(makeColumn(false, true), 1)[0];
        const double lamEuler = pi * pi * Em * Im / (Lb * Lb * Pcol);
        check("3D 释放模型屈曲与无释放铰支柱参考一致",
              std::abs(lamReleased - lamPinned) <= 1e-6 * std::abs(lamPinned)
                  ? 1.0 : 0.0, 1.0, 0.0);
        check("3D 释放模型屈曲逼近欧拉压杆闭式解",
              std::abs(lamReleased - lamEuler) / lamEuler < 0.02 ? 1.0 : 0.0,
              1.0, 0.0);
        check("3D 固结柱屈曲为铰支柱约 4 倍",
              std::abs(lamFixed / lamReleased - 4.0) < 0.05 ? 1.0 : 0.0,
              1.0, 0.0);
    }
}

// ---- 3D 分项预应力损失（JTG 3362-2018 §6.2，2D/3D 共用公式）----
void test3DPrestressLossSection() {
    std::printf("\n[27] 3D *PRESTRESS_LOSS / LOSSREF（分项损失）\n");
    const double sigmaCon = 1395e6, Ep = 1.95e11, Ec = 3.45e10, fpk = 1860e6;
    const double aEp = Ep / Ec;
    // 独立 oracle：按 §6.2.2~6.2.7 手算，与 input_format.md §6.4 算例同参数。
    const double sl1 = sigmaCon * (1.0 - std::exp(-(0.25 * 0.2 + 0.0015 * 10.0)));
    const double sl2 = 0.006 / 10.0 * Ep;
    const double sl3 = 2.0 * (35.0 - 15.0) * 1e6;
    const double sl4 = aEp * 8e6;
    const double spe = sigmaCon - sl1 - sl2 - sl4;      // 后张法传力锚固应力
    const double sl5 = 1.0 * 0.3 * (0.52 * spe / fpk - 0.26) * spe;
    const double sl6 = 0.9 * (Ep * 2e-4 + aEp * 8e6 * 2.0)
                     / (1.0 + 15.0 * 0.005 * 1.0);
    const double ratio = spe / sigmaCon;

    const std::string lossLine =
        "1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 MU=0.25 K=0.0015 "
        "THETA=0.2 X=10 DELTA_L=0.006 L=10 T1=15 T2=35 SIGMA_PC4=8e6 SIGMA_PC6=8e6 "
        "PSI=1.0 ZETA=0.3 ECS=2e-4 PHI=2.0 RHO=0.005 RHOPS=1.0 POST=1";
    const std::string stageLine =
        "1 ACTIVE=1 PRESTRESS=1:P=1000000:E=-0.5:LOSSREF=1";
    auto writeDat = [](const std::string& body, const std::string& path) {
        std::ofstream f(path);
        f << "*NODE\n1 0 0 0\n2 10 0 0\n"
          << "*ET\n1 BEAM\n"
          << "*MP\n1 E=2e11\n"
          << "*R\n1 A=0.01 IY=0.01 IZ=0.01 J=1e-4 G=8e10\n"
          << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
          << "*BOUNDARY\n1 1-6 0\n"
          << body << "\n*END\n";
    };
    auto badDat = [&](const std::string& body) {
        const std::string p = "_tmp_loss3d_bad.dat";
        writeDat(body, p);
        bool threw = false;
        try { Model3D mm = readModel3D(p); (void)mm; }
        catch (const std::exception&) { threw = true; }
        std::remove(p.c_str());
        return threw;
    };

    // ---- 判据 1：共享解析器与独立 oracle 一致 ----
    const auto [lid, li] = parsePrestressLossLine(lossLine);
    check("共享解析器读出表编号", static_cast<double>(lid), 1.0);
    check("共享解析器 σpe/σcon", effectivePrestressRatio(li), ratio, 1e-12);

    // ---- 判据 2：.dat 解析（表在 *STAGE 前）----
    {
        const std::string p = "_tmp_loss3d.dat";
        writeDat("*PRESTRESS_LOSS\n" + lossLine + "\n*STAGE\n" + stageLine, p);
        Model3D m = readModel3D(p);
        std::remove(p.c_str());
        check("表条目数", static_cast<double>(m.prestressLosses.size()), 1.0);
        const auto& ps = m.stages[0].prestresses[0];
        check("LOSSREF 编号", static_cast<double>(ps.lossRef), 1.0);
        check("已生成分项明细", ps.hasLossDetail ? 1.0 : 0.0, 1.0);
        check("σpe/σcon 写回 loss", ps.loss, ratio, 1e-12);
        check("σl1 摩擦", ps.lossDetail.sigmaL1, sl1, 1e-12);
        check("σl2 锚具变形", ps.lossDetail.sigmaL2, sl2, 1e-12);
        check("σl3 温差", ps.lossDetail.sigmaL3, sl3, 1e-12);
        check("σl4 弹性压缩", ps.lossDetail.sigmaL4, sl4, 1e-12);
        check("σl5 松弛", ps.lossDetail.sigmaL5, sl5, 1e-12);
        check("σl6 收缩徐变", ps.lossDetail.sigmaL6, sl6, 1e-12);
        check("σpe 传力锚固应力", ps.lossDetail.sigmaPe, spe, 1e-12);
        auto sr = solveModel3DStages(m);
        check("求解结果 Pe = P·σpe/σcon",
              sr[0].prestressForces[0].second, 1.0e6 * ratio, 1e-12);
        check("求解结果带分项明细",
              static_cast<double>(sr[0].prestressLossDetails.size()), 1.0);
    }

    // ---- 判据 3：表写在 *STAGE 之后也能引用（整份读完才 resolve）----
    {
        const std::string p = "_tmp_loss3d_late.dat";
        writeDat("*STAGE\n" + stageLine + "\n*PRESTRESS_LOSS\n" + lossLine, p);
        Model3D m = readModel3D(p);
        std::remove(p.c_str());
        check("表在 *STAGE 之后仍生效",
              m.stages[0].prestresses[0].loss, ratio, 1e-12);
    }

    // ---- 判据 4：只给 LOSS= 的默认路径逐位不变 ----
    {
        const std::string p = "_tmp_loss3d_plain.dat";
        writeDat("*STAGE\n1 ACTIVE=1 PRESTRESS=1:P=1000000:E=-0.5:LOSS=0.85", p);
        Model3D m = readModel3D(p);
        std::remove(p.c_str());
        const auto& ps = m.stages[0].prestresses[0];
        check("仅 LOSS= 时 loss 原样", ps.loss, 0.85);
        check("仅 LOSS= 时 lossRef=0", static_cast<double>(ps.lossRef), 0.0);
        check("仅 LOSS= 时不生成分项明细", ps.hasLossDetail ? 0.0 : 1.0, 1.0);
        auto sr = solveModel3DStages(m);
        check("仅 LOSS= 时 Pe=P·loss", sr[0].prestressForces[0].second, 850000.0);
        check("仅 LOSS= 时结果段无明细",
              static_cast<double>(sr[0].prestressLossDetails.size()), 0.0);
    }

    // ---- 判据 5：硬报错，不静默兜底 ----
    check("LOSS 与 LOSSREF 同时给 → 报错",
          badDat("*PRESTRESS_LOSS\n" + lossLine + "\n*STAGE\n"
                 + stageLine + ":LOSS=0.8") ? 1.0 : 0.0, 1.0);
    check("LOSSREF 引用不存在编号 → 报错",
          badDat("*PRESTRESS_LOSS\n" + lossLine + "\n*STAGE\n"
                 "1 ACTIVE=1 PRESTRESS=1:P=1000000:E=-0.5:LOSSREF=9") ? 1.0 : 0.0, 1.0);
    check("写了 LOSSREF 却没定义表 → 报错",
          badDat("*STAGE\n" + stageLine) ? 1.0 : 0.0, 1.0);
    const std::string badLoss =
        "1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 "
        "DELTA_L=0.6 L=1 POST=1";   // σl2 远大于 σcon → σpe/σcon < 0
    check("σpe/σcon 越界 → 报错",
          badDat("*PRESTRESS_LOSS\n" + badLoss + "\n*STAGE\n" + stageLine)
              ? 1.0 : 0.0, 1.0);
    {
        // 直接构造模型、绕过 readModel3D 的 resolve：求解必须明确报错，
        // 不能拿未解析的 loss=1.0 悄悄算一遍。
        Model3D m = prestressBeam(true, -0.5);
        Model3D::Stage3D st; st.id = 1; st.activate = {1};
        Model3D::Prestress3D ps;
        ps.id = 1; ps.elems = {1}; ps.P = 1.0e6; ps.e = -0.5; ps.lossRef = 1;
        st.prestresses.push_back(ps);
        m.stages = {st};
        m.prestressLosses[1] = li;
        bool threw = false;
        try { solveModel3DStages(m); }
        catch (const std::exception&) { threw = true; }
        check("未 resolve 直接求解 → 报错", threw ? 1.0 : 0.0, 1.0);
        resolvePrestressLosses3D(m);
        auto sr = solveModel3DStages(m);
        check("resolve 后 Pe = P·ratio",
              sr[0].prestressForces[0].second, 1.0e6 * ratio, 1e-12);
    }

    // ---- 判据 6：3D STAGEEVOL=1 阶段龄期演化（与 2D 同源附录 C）----
    const std::string evLoss =
        "1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 MU=0 K=0 THETA=0 "
        "X=0 DELTA_L=0 L=30 T1=0 T2=0 SIGMA_PC4=0 SIGMA_PC6=8e6 PSI=0 ZETA=0.3 "
        "ECS=0 PHI=0 RHO=0.005 RHOPS=1 POST=1 C2D=1 EPS0=0.529e-3 PHI0=2.0 "
        "C_RH=55 C_H=100 C_T0=7 C_TS=3 C_T=100 FINAL=1 STAGEEVOL=1";
    auto badSolve = [&](const std::string& body) {
        const std::string p = "_tmp_loss3d_stageev_bad.dat";
        writeDat(body, p);
        bool threw = false;
        try {
            Model3D mm = readModel3D(p);
            (void)solveModel3DStages(mm);
        } catch (const std::exception&) { threw = true; }
        std::remove(p.c_str());
        return threw;
    };
    const double alphaEp = 1.95e11 / 3.45e10;
    const double betaS = std::sqrt(97.0 / (350.0 + 97.0));
    const double betaS0 = std::sqrt(4.0 / (350.0 + 4.0));
    double betaH = 150.0 * (1.0 + std::pow(1.2 * 55.0 / 100.0, 18.0)) + 250.0;
    if (betaH > 1500.0) betaH = 1500.0;
    const double phiDev = 2.0 * std::pow(93.0 / (betaH + 93.0), 0.3);
    const double sl6ev = 0.9 * (1.95e11 * 0.529e-3 * (betaS - betaS0)
                                + alphaEp * 8e6 * phiDev)
                       / (1.0 + 15.0 * 0.005);
    const double ratioEv = 1.0 - sl6ev / 1395e6;
    {
        const std::string p = "_tmp_loss3d_stageev.dat";
        writeDat("*PRESTRESS_LOSS\n" + evLoss + "\n*STAGE\n"
                 "1 TIME=7 ACTIVE=1 PRESTRESS=1:P=1000000:E=0:LOSSREF=1\n"
                 "2 TIME=100", p);
        Model3D m = readModel3D(p);
        std::remove(p.c_str());
        check("3D STAGEEVOL 解析标记（不等同静态比值）",
              m.stages[0].prestresses[0].stageEvolveConfigured ? 1.0 : 0.0,
              1.0, 0.0);
        const auto sr = solveModel3DStages(m);
        check("3D STAGEEVOL 阶段1 Pe=P（t0 即时）",
              sr[0].prestressForces[0].second, 1.0e6, 1e-12);
        check("3D STAGEEVOL 阶段1 明细 σl6=0",
              sr[0].prestressLossDetails.empty() ? -1.0 :
                  std::get<1>(sr[0].prestressLossDetails[0]).sigmaL6,
              0.0, 1e-12);
        check("3D STAGEEVOL 两阶段均输出当前状态历史",
              sr[0].prestressStates.size() == 1 && sr[1].prestressStates.size() == 1
                  ? 1.0 : 0.0, 1.0, 0.0);
        check("3D STAGEEVOL 阶段2 状态 Pe/σl6 随龄期演化",
              !sr[1].prestressStates.empty()
                  ? sr[1].prestressStates[0].Pe : -1.0,
              1.0e6 * ratioEv, 1e-9);
        check("3D STAGEEVOL 阶段2 状态 σl6",
              !sr[1].prestressStates.empty()
                  ? sr[1].prestressStates[0].detail.sigmaL6 : -1.0,
              sl6ev, 1e-9);
        const auto fin = compute3DFinalStageBeamForces(m, sr);
        double nfin = 0.0;
        for (const auto& row : fin)
            if (row.elem == 1 && row.end == 1) nfin = row.N;
        check("3D STAGEEVOL 成桥轴力按 t=100 演化",
              nfin, -1.0e6 * ratioEv, 1e-9);
    }
    check("3D STAGEEVOL 缺 FINAL=1 → 报错",
          badDat("*PRESTRESS_LOSS\n"
                 + [] {
                       std::string s =
                           "1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 "
                           "MU=0 K=0 THETA=0 X=0 DELTA_L=0 L=30 T1=0 T2=0 "
                           "SIGMA_PC4=0 SIGMA_PC6=8e6 PSI=0 ZETA=0.3 ECS=0 PHI=0 "
                           "RHO=0.005 RHOPS=1 POST=1 C2D=1 EPS0=0.529e-3 PHI0=2.0 "
                           "C_RH=55 C_H=100 C_T0=7 C_TS=3 C_T=100 STAGEEVOL=1";
                       return s;
                   }()
                 + "\n*STAGE\n1 TIME=7 ACTIVE=1 PRESTRESS=1:P=1000000:E=0:LOSSREF=1\n2 TIME=100")
              ? 1.0 : 0.0, 1.0, 0.0);
    check("3D STAGEEVOL 缺 C2D=1 → 报错",
          badDat("*PRESTRESS_LOSS\n1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 "
                 "FPK=1860e6 L=30 FINAL=1 STAGEEVOL=1\n*STAGE\n"
                 "1 TIME=7 ACTIVE=1 PRESTRESS=1:P=1000000:E=0:LOSSREF=1") ? 1.0 : 0.0,
          1.0, 0.0);
    check("3D STAGEEVOL 与 C_SKIP=1 冲突 → 报错",
          badDat("*PRESTRESS_LOSS\n" + evLoss + " C_SKIP=1\n*STAGE\n"
                 "1 TIME=7 ACTIVE=1 PRESTRESS=1:P=1000000:E=0:LOSSREF=1") ? 1.0 : 0.0,
          1.0, 0.0);
    check("3D STAGEEVOL 原始输入 TIME 全局倒退 → 报错",
          badSolve("*PRESTRESS_LOSS\n" + evLoss + "\n*STAGE\n"
                   "1 TIME=100 ACTIVE=1\n"
                   "2 TIME=7 PRESTRESS=1:P=1000000:E=0:LOSSREF=1\n"
                   "3 TIME=50") ? 1.0 : 0.0, 1.0, 0.0);
    check("3D STAGEEVOL 阶段 TIME=0 → 报错",
          badSolve("*PRESTRESS_LOSS\n" + evLoss + "\n*STAGE\n"
                   "1 TIME=0 ACTIVE=1 PRESTRESS=1:P=1000000:E=0:LOSSREF=1\n"
                   "2 TIME=100") ? 1.0 : 0.0, 1.0, 0.0);
}

void test3DStageCreepShrinkageAge() {
    std::printf("\n[3D-13] 线性施工阶段龄期徐变曲线与 JTG 收缩增量\n");
    const double E = 2.0e10, A = 0.25, I = 1.0, J = 0.1, G = 8.0e9;
    const double L = 5.0, P = -1000.0;
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto dir = std::filesystem::temp_directory_path();
    const std::string base = "fem_creep_age_3d_" + std::to_string(stamp);
    auto loadModel = [&](const std::string& tag, const std::string& body) {
        const auto p = dir / (base + "_" + tag + ".dat");
        { std::ofstream out(p); out << body; }
        Model3D m = readModel3D(p.string());
        std::remove(p.string().c_str());
        return m;
    };
    const std::string cant =
        "*NODE\n1 0 0 0\n2 5 0 0\n*ET\n1 BEAM\n*MP\n1 E=2e10 DENS=0\n"
        "*R\n1 A=0.25 IY=1.0 IZ=1.0 J=0.1 G=8e9 HTH=200\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*BOUNDARY\n1 1-6 0\n";
    auto tipZ = [&](const Model3D& m) {
        const auto stages = solveModel3DStages(m);
        const auto disp = compute3DFinalStageDisplacement(m, stages);
        for (const auto& d : disp)
            if (d.node == 2 && d.dof == 3) return d.minVal;
        return 0.0;
    };
    const std::string load1 =
        "*STAGE_LOAD\n1 NODE=2 DOF=3 VALUE=-1000\n*END\n";

    const Model3D mStatic = loadModel("static", cant
        + "*STAGE\n1 ACTIVE=1\n" + load1);
    const double uStatic = tipZ(mStatic);
    const double uExact = P * L * L * L / (3.0 * E * I);
    check("3D 静态悬臂端挠度闭式", uStatic, uExact, 1e-9);

    const std::string creepAnalytic =
        "*CREEP PHI0=2.0 T0=7.0 BETAH=700.0 POWER=0.3 CHI=0.8\n";
    const std::string stagesAge =
        "*STAGE\n1 TIME=7 ACTIVE=1\n2 TIME=100\n" + load1;
    const Model3D mAge = loadModel("age", cant + creepAnalytic + stagesAge);
    const double dphiAnalytic = creepCoefficientAt3D(mAge, 100.0)
                              - creepCoefficientAt3D(mAge, 7.0);
    const double uAge = tipZ(mAge);
    check("3D 解析龄期徐变端位移 = (1+Δφ)u1",
          uAge, uStatic * (1.0 + dphiAnalytic), 1e-9);

    const Model3D mManual = loadModel("manual", cant
        + "*STAGE\n1 ACTIVE=1\n2 DPHI=" + std::to_string(dphiAnalytic)
        + "\n" + load1);
    check("3D 龄期徐变与手写 DPHI 同值",
          tipZ(mManual), uAge, 1e-10);

    const Model3D mOverride = loadModel("override", cant + creepAnalytic
        + "*STAGE\n1 TIME=7 ACTIVE=1\n2 TIME=100 DPHI=99.0\n" + load1);
    check("3D 有 TIME 时龄期曲线优先于手写 DPHI",
          tipZ(mOverride), uAge, 1e-10);

    const Model3D mNoTime = loadModel("notime", cant + creepAnalytic
        + "*STAGE\n1 ACTIVE=1\n2\n" + load1);
    check("3D 龄期曲线无 TIME 不产生徐变",
          tipZ(mNoTime), uStatic, 1e-10);

    const Model3D mJtg = loadModel("jtg", cant
        + "*CREEP RH=55 FCM=40 T0=7 CHI=0.8\n" + stagesAge);
    const double dphiJtg = creepCoefficientAt3D(mJtg, 100.0, 200.0)
                          - creepCoefficientAt3D(mJtg, 7.0, 200.0);
    check("3D JTG RH/FCM 按理论厚度 Δφ 施加",
          tipZ(mJtg), uStatic * (1.0 + dphiJtg), 1e-9);

    const std::string fixed =
        "*NODE\n1 0 0 0\n2 5 0 0\n*ET\n1 BEAM\n*MP\n1 E=2e10 DENS=0\n"
        "*R\n1 A=0.25 IY=1.0 IZ=1.0 J=0.1 G=8e9 HTH=200\n"
        "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*BOUNDARY\n1 1-6 0\n2 1 0\n"
        "*CREEP RH=55 FCM=40 T0=7 CHI=0.8\n"
        "*STAGE\n1 TIME=7 ACTIVE=1\n2 TIME=100\n3 TIME=200\n*END\n";
    const Model3D mShr = loadModel("shrink", fixed);
    const auto srShr = solveModel3DStages(mShr);
    const auto finShr = compute3DFinalStageBeamForces(mShr, srShr);
    double nI = 0.0, nJ = 0.0;
    for (const auto& f : finShr) {
        if (f.end == 1) nI = f.N;
        if (f.end == 2) nJ = f.N;
    }
    const double eps200 = jtg3362ShrinkageStrain(200.0, 7.0, 7.0, 55.0, 200.0, 40.0);
    const double eps100 = jtg3362ShrinkageStrain(100.0, 7.0, 7.0, 55.0, 200.0, 40.0);
    const double p2 = E * A * eps100;
    const double p3 = E * A * (eps200 - eps100);
    const double dphi3 = creepCoefficientAt3D(mShr, 200.0, 200.0)
                       - creepCoefficientAt3D(mShr, 100.0, 200.0);
    // 第三阶段的 JTG 收缩增量同时松弛上一阶段已积累的收缩压应力：
    // N_final = P2 + P3 - Δφ3·P2。
    const double pShr = p2 + p3 - dphi3 * p2;
    check("3D JTG 龄期收缩+徐变松弛累计端轴力 i", nI, pShr, 1e-9);
    check("3D JTG 龄期收缩+徐变松弛累计端轴力 j", nJ, pShr, 1e-9);

    Model3D mShr100 = mShr;
    mShr100.stages.pop_back();
    const auto sr100 = solveModel3DStages(mShr100);
    const auto fin100 = compute3DFinalStageBeamForces(mShr100, sr100);
    double n100 = 0.0;
    for (const auto& f : fin100) if (f.end == 1) n100 = f.N;
    check("3D JTG 龄期收缩中间阶段轴力", n100, E * A * eps100, 1e-9);

    const Model3D mBack = loadModel("back", cant + creepAnalytic
        + "*STAGE\n1 TIME=100 ACTIVE=1\n2 TIME=7\n" + load1);
    bool backThrew = false;
    try { (void)solveModel3DStages(mBack); }
    catch (const std::exception&) { backThrew = true; }
    check("3D 徐变龄期 TIME 倒退显式拒绝", backThrew ? 1.0 : 0.0, 1.0, 0.0);
}

int main() {
    setupConsoleUTF8();
    std::setvbuf(stdout, nullptr, _IONBF, 0);   // 崩溃时也能看到已输出的内容
    std::printf("========== 3D 解析解断言测试 ==========\n");
    try {
        test3DCantilever();
        test3DAxialBar();
        test3DSupportSettlement();
        test3DMixedBeamTruss();
        test3DInfluenceSurfaceTransverse();
        test3DBeamEnvelope();
        test3DTorsion();
        test3DObliqueCantilever();
        test3DModalAndBuckling();
        test3DVariableSection();
        test3DBeam7Torsion();
        test3DBeam7Influence();
        testBeamElementUnification();
        testDofMapUnification();
        testUnifiedEndForces();
        testElasticSupport();
        testJtgD60AutoLaneLoad();
        testCompactInput();
        test3DStageCableTension();
        test3DStagePrestress();
        test3DStageCurvedPrestress();
        test3DStagePrestressLifecycle();
        test3DStagePrestressProfile();
        test3DBeamRelease();
        test3DPrestressLossSection();
        test3DTemperatureProfile();
        test3DStageElementLoad();
        test3DStageGravity();
        test3DStageTemperature();
        test3DNonStageStaticFallback();
        test3DStageUnload();
        test3DStageBoundaryChanges();
        test3DStageCreepShrinkageAge();
    } catch (const std::exception& e) {
        std::printf("\n[ERROR] 异常: %s\n", e.what());
        ++g_fail;
    }

    std::printf("\n====================================\n");
    std::printf("通过 %d 项，失败 %d 项\n", g_pass, g_fail);
    if (g_fail != 0) {
        std::printf("结果：FAIL —— 数值结果与解析解不符\n");
        return 1;
    }
    std::printf("结果：ALL PASS —— 数值结果与解析解一致\n");
    return 0;
}
