// ============================================================
// 2D 解析解断言测试
// ============================================================

#include "fem_2d.hpp"
#include "section.hpp"
#include "prestress_loss.hpp"
#include "prestress_loss_output_2d.hpp"
#include "code_loads.hpp"
#include "test_common.hpp"

#include <cmath>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

using namespace fem;

namespace {


Model2D straightBeam(double L, int nElem, double E, double A, double I) {
    Model2D m;
    m.title = "straight beam";
    for (int i = 0; i <= nElem; ++i)
        m.nodes[i + 1] = Eigen::Vector2d(L * i / static_cast<double>(nElem), 0.0);
    for (int e = 0; e < nElem; ++e) {
        Model2D::Element el;
        el.id = e + 1;
        el.type = "BEAM";
        el.E = E; el.A = A; el.I = I;
        el.conn = {e + 1, e + 2};
        m.elements.push_back(el);
    }
    return m;
}

double nodalDisp(const Model2D& m, const ModelResult& r, int node, int dof) {
    std::vector<int> ids;
    for (const auto& [id, c] : m.nodes) ids.push_back(id);
    for (std::size_t i = 0; i < ids.size(); ++i)
        if (ids[i] == node) return r.U(3 * static_cast<int>(i) + (dof - 1));
    throw std::runtime_error("节点不存在: " + std::to_string(node));
}

double nodalReaction(const Model2D& m, const ModelResult& r, int node, int dof) {
    std::vector<int> ids;
    for (const auto& [id, c] : m.nodes) ids.push_back(id);
    for (std::size_t i = 0; i < ids.size(); ++i)
        if (ids[i] == node) return r.R(3 * static_cast<int>(i) + (dof - 1));
    throw std::runtime_error("节点不存在: " + std::to_string(node));
}

constexpr double E  = 2.0e11;   // Pa（钢）
constexpr double A  = 0.02;     // m^2
constexpr double I  = 8.0e-4;   // m^4
constexpr double L  = 30.0;     // m
constexpr double P  = 1.0e5;    // N
constexpr double q  = 2.0e4;    // N/m

void testSimplySupportedPointLoad() {
    std::printf("\n[1] 简支梁 跨中集中力 P\n");
    const int n = 2;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});      // 左铰：u
    m.constraints.push_back({1, 2, 0.0});      // 左铰：v
    m.constraints.push_back({n + 1, 2, 0.0});  // 右滚：v
    const int mid = n / 2 + 1;                 // 节点 2
    m.loads.push_back({mid, 2, -P});

    const ModelResult r = solveModel2D(m);
    const double exact = -P * L * L * L / (48.0 * E * I);
    check("跨中挠度  δ=PL³/(48EI)", nodalDisp(m, r, mid, 2), exact);

    // 支座反力各 P/2
    check("左支座反力  R=P/2", nodalReaction(m, r, 1, 2), P / 2.0);
    check("右支座反力  R=P/2", nodalReaction(m, r, n + 1, 2), P / 2.0);
}

void testCantileverPointLoad() {
    std::printf("\n[2] 悬臂梁 端部集中力 P\n");
    const int n = 1;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({1, 3, 0.0});   // 固定端
    m.loads.push_back({n + 1, 2, -P});

    const ModelResult r = solveModel2D(m);
    check("端部挠度  δ=PL³/(3EI)", nodalDisp(m, r, n + 1, 2), -P * L * L * L / (3.0 * E * I));
    check("端部转角  θ=PL²/(2EI)", nodalDisp(m, r, n + 1, 3), -P * L * L / (2.0 * E * I));
    check("固定端反力  R=P",       nodalReaction(m, r, 1, 2), P);
}

void testSimplySupportedUDL() {
    std::printf("\n[3] 简支梁 均布荷载 q\n");
    const int n = 4;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({n + 1, 2, 0.0});
    for (int e = 1; e <= n; ++e)
        m.elemLoads.push_back({e, "GY", -q, -q});

    const ModelResult r = solveModel2D(m);
    const int mid = n / 2 + 1;
    check("跨中挠度  δ=5qL⁴/(384EI)", nodalDisp(m, r, mid, 2),
          -5.0 * q * L * L * L * L / (384.0 * E * I));
    check("支座反力  R=qL/2",         nodalReaction(m, r, 1, 2), q * L / 2.0);

    // 跨中弯矩（取绝对值比较，避免符号约定纠缠）
    double mMax = 0.0;
    for (const auto& f : elementForces2D(m, r.U))
        mMax = std::max(mMax, std::max(std::abs(f.M1), std::abs(f.M2)));
    check("跨中弯矩  |M|=qL²/8", mMax, q * L * L / 8.0);
}

void testCantileverUDL() {
    std::printf("\n[4] 悬臂梁 均布荷载 q\n");
    const int n = 4;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({1, 3, 0.0});
    for (int e = 1; e <= n; ++e)
        m.elemLoads.push_back({e, "GY", -q, -q});

    const ModelResult r = solveModel2D(m);
    check("端部挠度  δ=qL⁴/(8EI)", nodalDisp(m, r, n + 1, 2),
          -q * L * L * L * L / (8.0 * E * I));
    check("固定端弯矩  |M|=qL²/2",
          std::abs(elementForces2D(m, r.U).front().M1), q * L * L / 2.0);
}

void testBeamSignConvention() {
    std::printf("\n[5] 梁端力符号约定\n");

    // 5a. 悬臂梁端部向下集中力：固定端为"上侧受拉"→ M1 应为负。
    {
        Model2D m = straightBeam(L, 1, E, A, I);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({1, 3, 0.0});
        m.loads.push_back({2, 2, -P});
        const ModelResult r = solveModel2D(m);
        const auto forces = elementForces2D(m, r.U);
        const auto& f = forces.front();
        // 固定端弯矩 = -P*L（上侧受拉，按约定应为负）
        check("悬臂固定端 M1 = -PL（上侧受拉为负）", f.M1, -P * L);
        // 剪力约定：V1/V2 均为"截面剪力向上作用于单元"为正。
        // 悬臂常剪力 = P，因此两端均为 +P。
        check("悬臂左端剪力 V1 = P",  f.V1, P);
        check("悬臂右端剪力 V2 = P",  f.V2, P);
        // 轴力为零
        check("悬臂轴力 N1 = 0", f.N1, 0.0, 1e-12);
    }

    // 5b. 简支梁跨中向下集中力：跨中为"下侧受拉"→ M 应为正。
    {
        const int n = 2;
        Model2D m = straightBeam(L, n, E, A, I);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({n + 1, 2, 0.0});
        m.loads.push_back({2, 2, -P});            // 节点 2 为跨中
        const ModelResult r = solveModel2D(m);
        const auto forces = elementForces2D(m, r.U);
        // 单元 1（左半跨）：节点 2 端弯矩 M2 = +PL/4（下侧受拉）
        check("简支左半跨 M2 = +PL/4（下侧受拉为正）", forces[0].M2, P * L / 4.0);
        // 单元 2（右半跨）：节点 2 端弯矩 M1 = +PL/4
        check("简支右半跨 M1 = +PL/4（下侧受拉为正）", forces[1].M1, P * L / 4.0);
    }

    // 5c. 轴力杆受拉：N1 = N2 = +F（拉力为正）。
    {
        Model2D m;
        m.nodes[1] = Eigen::Vector2d(0.0, 0.0);
        m.nodes[2] = Eigen::Vector2d(L, 0.0);
        Model2D::Element el;
        el.id = 1; el.type = "TRUSS"; el.E = E; el.A = A; el.conn = {1, 2};
        m.elements.push_back(el);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({2, 2, 0.0});
        m.loads.push_back({2, 1, P});   // 节点 2 受向右拉力
        const ModelResult r = solveModel2D(m);
        const auto forces = elementForces2D(m, r.U);
        check("桁架拉杆 N1 = +F（受拉为正）", forces.front().N1, P);
        check("桁架拉杆 N2 = +F（受拉为正）", forces.front().N2, P);
    }

    // 5d. 轴力杆受压：N1 = N2 = -F（压力为负）。
    {
        Model2D m;
        m.nodes[1] = Eigen::Vector2d(0.0, 0.0);
        m.nodes[2] = Eigen::Vector2d(L, 0.0);
        Model2D::Element el;
        el.id = 1; el.type = "TRUSS"; el.E = E; el.A = A; el.conn = {1, 2};
        m.elements.push_back(el);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({2, 2, 0.0});
        m.loads.push_back({2, 1, -P});  // 节点 2 受向左压力
        const ModelResult r = solveModel2D(m);
        const auto forces = elementForces2D(m, r.U);
        check("桁架压杆 N1 = -F（受压为负）", forces.front().N1, -P);
        check("桁架压杆 N2 = -F（受压为负）", forces.front().N2, -P);
    }
}

void testAxialBar() {
    std::printf("\n[6] 桁架杆 轴向拉伸\n");
    Model2D m;
    m.nodes[1] = Eigen::Vector2d(0.0, 0.0);
    m.nodes[2] = Eigen::Vector2d(L, 0.0);
    Model2D::Element el;
    el.id = 1; el.type = "TRUSS"; el.E = E; el.A = A; el.conn = {1, 2};
    m.elements.push_back(el);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({2, 2, 0.0});
    m.loads.push_back({2, 1, P});

    const ModelResult r = solveModel2D(m);
    check("轴向伸长  δ=PL/(EA)", nodalDisp(m, r, 2, 1), P * L / (E * A));

    const auto forces = elementForces2D(m, r.U);
    check("轴力  N=P", forces.front().N1, P);
}

void testContinuousBeam() {
    std::printf("\n[7] 两跨连续梁 均布荷载（超静定）\n");
    const int nPerSpan = 4;
    const int n = 2 * nPerSpan;
    Model2D m = straightBeam(2.0 * L, n, E, A, I);
    const int left = 1, midNode = nPerSpan + 1, right = n + 1;
    m.constraints.push_back({left, 1, 0.0});
    m.constraints.push_back({left, 2, 0.0});
    m.constraints.push_back({midNode, 2, 0.0});
    m.constraints.push_back({right, 2, 0.0});
    for (int e = 1; e <= n; ++e)
        m.elemLoads.push_back({e, "GY", -q, -q});

    const ModelResult r = solveModel2D(m);
    // 两跨等跨等载：中支座反力 1.25 qL，端支座 0.375 qL，合计 2qL
    check("中支座反力  R=1.25qL", nodalReaction(m, r, midNode, 2), 1.25 * q * L, 1e-6);
    check("端支座反力  R=0.375qL", nodalReaction(m, r, left, 2), 0.375 * q * L, 1e-6);
    const double total = nodalReaction(m, r, left, 2) + nodalReaction(m, r, midNode, 2)
                       + nodalReaction(m, r, right, 2);
    check("反力合计  ΣR=2qL（整体平衡）", total, 2.0 * q * L, 1e-6);
}

void testCreepAEMM() {
    std::printf("\n[14] 徐变 AEMM（可重入 / 逐阶段 / 多 spec）\n");

    const int n = 2;
    const double chi = 0.8;
    const double phi = 1.5;

    // 基准：无徐变的弹性解
    Model2D base = straightBeam(L, n, E, A, I);
    base.constraints.push_back({1, 1, 0.0});
    base.constraints.push_back({1, 2, 0.0});
    base.constraints.push_back({n + 1, 2, 0.0});
    base.loads.push_back({2, 2, -P});
    const double d0 = std::abs(nodalDisp(base, solveModel2D(base), 2, 2));

    auto makeCreepModel = [&]() {
        Model2D m = straightBeam(L, n, E, A, I);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({n + 1, 2, 0.0});
        m.loads.push_back({2, 2, -P});
        Model2D::CreepSpec cs;
        cs.all = true;
        cs.phi = phi;
        cs.chi = chi;
        m.creepSpecs = {cs};
        snapshotBaseModulus(m);
        return m;
    };

    // (a) 徐变放大倍数 (1 + χφ)
    {
        Model2D m = makeCreepModel();
        processTimeEffects(m);
        const double d = std::abs(nodalDisp(m, solveModel2D(m), 2, 2));
        check("徐变长期挠度 = 弹性挠度 × (1+χφ)", d, d0 * (1.0 + chi * phi), 1e-10);
    }

    // (b) 可重入：再处理一次，结果必须完全不变
    //     （旧实现 `e.E *= factor` 会把模量折减两次）
    {
        Model2D m = makeCreepModel();
        processTimeEffects(m);
        const double E1 = m.elements[0].E;
        processTimeEffects(m);
        processTimeEffects(m);
        const double E3 = m.elements[0].E;
        check("processTimeEffects 幂等（调用 3 次模量不变）", E3, E1, 1e-14);
        check("折减后模量 = E0/(1+χφ)", E1, E / (1.0 + chi * phi), 1e-12);
    }

    // (c) 多 spec 不连乘：两条相同 spec 折减一次，而不是平方
    {
        Model2D m = makeCreepModel();
        m.creepSpecs.push_back(m.creepSpecs.front());
        processTimeEffects(m);
        check("两条相同 *CREEP 仅折减一次", m.elements[0].E,
              E / (1.0 + chi * phi), 1e-12);
    }

    // (d) 逐阶段 AEMM：Δφ = φ(t_now) - φ(t_load)
    //     晚加载的单元折减少（Δφ 小），早加载的折减多。
    {
        const double tLoad = 100.0;
        const double tNow  = 1000.0;
        Model2D m = makeCreepModel();
        m.creepSpecs.front().phi = 0.0;   // 强制走龄期路径
        std::map<int, double> loadAge;
        for (const auto& e : m.elements) loadAge[e.id] = tLoad;
        processTimeEffects(m, &loadAge, tNow);

        const double phiNow = creepCoefficientAt(m, tNow);
        const double phiT0  = creepCoefficientAt(m, tLoad);
        const double dphi   = std::max(0.0, phiNow - phiT0);
        check("逐阶段 AEMM：E_eff = E0/(1+χΔφ)", m.elements[0].E,
              E / (1.0 + chi * dphi), 1e-12);

        // 晚加载（Δφ 小）的有效模量必须高于早加载（Δφ 大）
        std::map<int, double> early;
        for (const auto& e : m.elements) early[e.id] = 0.0;
        Model2D m2 = makeCreepModel();
        m2.creepSpecs.front().phi = 0.0;
        processTimeEffects(m2, &early, tNow);
        if (m.elements[0].E > m2.elements[0].E && dphi > 0.0) {
            ++g_pass;
            std::printf("  [PASS] %-44s late=%.6g > early=%.6g\n",
                        "晚加载单元模量高于早加载单元",
                        m.elements[0].E, m2.elements[0].E);
        } else {
            ++g_fail;
            std::printf("  [FAIL] %-44s late=%.6g early=%.6g dphi=%g\n",
                        "晚加载单元模量高于早加载单元",
                        m.elements[0].E, m2.elements[0].E, dphi);
        }
    }

    // (e) 多阶段：阶段 2 的有效模量必须是 E0/(1+χ·(φ(t2)-φ(t0)))，
    //     而不是旧实现的逐级累乘 E0/((1+χφ1)(1+χφ2))。
    //     判据用简支梁跨中挠度 δ = PL³/(48·Eeff·I)。
    {
        Model2D m = straightBeam(L, 2, E, A, I);
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({3, 2, 0.0});
        // 时变徐变只在给了时变模型时才启用；CURVE 且无数据点时会自动关闭。
        m.creepModel = "CEB90";
        m.creepPhi0 = 2.0; m.creepT0 = 7.0;
        m.creepBetaH = 700.0; m.creepPower = 0.3;

        Model2D::Stage s1;
        s1.id = 1;
        s1.time = 100.0;
        s1.activate = {1, 2};          // 第 1 阶段安装，加载龄期 = 0
        Model2D::Stage s2;
        s2.id = 2;
        s2.time = 1000.0;              // 第 2 阶段才加载
        s2.loads.push_back({2, 2, -P});
        m.stages = {s1, s2};

        const auto res = solveModel2DStages(m);
        // 节点 2 是 0-based 索引 1，dof 2 → 3*1 + 1 = 4
        const double d2 = std::abs(res.back().U(4));

        const double phi1 = creepCoefficientAt(m, 100.0);
        const double phi2 = creepCoefficientAt(m, 1000.0);
        const double EeffNew = E / (1.0 + 0.8 * (phi2 - 0.0));            // AEMM
        const double EeffOld = E / ((1.0 + 0.8 * phi1) * (1.0 + 0.8 * phi2)); // 旧累乘
        const double dNew = P * L * L * L / (48.0 * EeffNew * I);
        const double dOld = P * L * L * L / (48.0 * EeffOld * I);

        check("两阶段徐变 阶段2 挠度（AEMM）", d2, dNew, 1e-8);
        const double gap = std::abs(d2 - dOld) / dOld;
        if (gap > 1e-2) {
            ++g_pass;
            std::printf("  [PASS] %-44s 与旧累乘值差 %.1f%%\n",
                        "已不是旧的逐级累乘（修复生效）", gap * 100.0);
        } else {
            ++g_fail;
            std::printf("  [FAIL] %-44s 差仅 %.3g%%，疑似仍在累乘\n",
                        "已不是旧的逐级累乘（修复生效）", gap * 100.0);
        }
    }
}

void testNonlinearTwoBarTruss() {
    std::printf("\n[15] 非线性 两杆桁架（von Mises）+ 收敛保障\n");

    const double b = 2.0;      // 半跨
    const double h = 0.5;      // 初始矢高（浅桁架 → 强几何非线性）
    const double Abar = 1.0e-3;
    const double L0 = std::sqrt(b * b + h * h);

    Model2D m;
    m.analysisType = "NONLINEAR";
    m.nodes[1] = Eigen::Vector2d(-b, 0.0);
    m.nodes[2] = Eigen::Vector2d(0.0, h);
    m.nodes[3] = Eigen::Vector2d(b, 0.0);
    for (int e = 0; e < 2; ++e) {
        Model2D::Element el;
        el.id = e + 1;
        el.type = "TRUSS";
        el.E = E; el.A = Abar; el.I = 0.0;
        el.conn = {e + 1, e + 2};
        m.elements.push_back(el);
    }
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({3, 1, 0.0});
    m.constraints.push_back({3, 2, 0.0});

    // 解析解：给定顶点下沉 v，反算所需荷载 P(v)。
    // 顶点下移 → 杆长 L 变短 → 杆受压（N<0）→ 竖向分力向上抵抗外荷载，
    // 故 P = -2·N·(h-v)/L，N = EA·(L-L0)/L0。
    auto loadForDisp = [&](double v) {
        const double L = std::sqrt(b * b + (h - v) * (h - v));
        const double N = E * Abar * (L - L0) / L0;
        return -2.0 * N * (h - v) / L;
    };

    // 取一个位于"上升段"（远低于失稳临界点）的荷载，二分求解析位移。
    const double Pdown = 8.0e5;
    const double hiBound = 0.12;   // P(v) 在 [0, 0.12] 上单调递增
    auto solveExact = [&]() {
        double lo = 0.0, hi = hiBound;
        for (int i = 0; i < 200; ++i) {
            const double mid = 0.5 * (lo + hi);
            if (loadForDisp(mid) < Pdown) lo = mid; else hi = mid;
        }
        return 0.5 * (lo + hi);
    };
    const double vExact = solveExact();

    // 线性解作为对照：确认这个算例确实处在非线性显著区（否则测不出东西）
    const double kLin = 2.0 * (E * Abar / L0) * (h / L0) * (h / L0);
    const double vLin = Pdown / kLin;
    std::printf("  参考：线性解 v=%.6g，非线性解 v=%.6g（相差 %.1f%%）\n",
                vLin, vExact, 100.0 * (vExact - vLin) / vLin);
    if (std::abs(vExact - vLin) / vLin < 0.05) {
        ++g_fail;
        std::printf("  [FAIL] 算例非线性效应不足 5%%，测不出非线性内核的问题\n");
    }

    // (a) 不分級 + 线搜索：与解析解对比
    m.loads.push_back({2, 2, -Pdown});
    const ModelResult r1 = solveModel2D(m);
    const double v1 = -nodalDisp(m, r1, 2, 2);
    check("两杆桁架 顶点下沉（不分級）", v1, vExact, 1e-6);

    // (b) 荷载分级 8 步：结果必须与不分級一致
    {
        Model2D ms = m;
        ms.nonlinearLoadSteps = 8;
        const ModelResult r2 = solveModel2D(ms);
        const double v2 = -nodalDisp(ms, r2, 2, 2);
        check("两杆桁架 顶点下沉（8 级加载）", v2, vExact, 1e-6);
        check("分级与不分级结果一致", v2, v1, 1e-7);
    }

    // (c) 关掉线搜索：正常收敛工况下结果仍应一致
    {
        Model2D ms = m;
        ms.nonlinearLineSearch = false;
        const ModelResult r3 = solveModel2D(ms);
        check("关闭线搜索 结果仍一致",
              -nodalDisp(ms, r3, 2, 2), vExact, 1e-6);
    }

    // (d) 不收敛时返回"部分成功结果"而不是直接抛异常
    {
        Model2D ms = m;
        ms.nonlinearThrowOnFailure = false;
        ms.nonlinearTol = 1e-30;          // 容差低于机器精度 → 必然达不到
        ms.nonlinearMaxIter = 5;
        ms.nonlinearLoadSteps = 1;
        NonlinearDiag diag;
        const ModelResult r4 = solveModel2D(ms, SolverType::SimplicialLDLT,
                                            nullptr, nullptr, &diag);
        if (!r4.nonlinearConverged) {
            ++g_pass;
            std::printf("  [PASS] %-44s 已施加%.1f%%荷载\n",
                        "不收敛时返回部分结果（不抛异常）", diag.loadRatio * 100.0);
        } else {
            ++g_fail;
            std::printf("  [FAIL] %-44s 竟然判定为收敛\n", "不收敛时返回部分结果（不抛异常）");
        }
        if (!diag.failureReason.empty() && diag.maxResidualNode >= 0 &&
            !diag.residualHistory.empty()) {
            ++g_pass;
            std::printf("  [PASS] %-44s 最大残差 节点%d dof%d\n",
                        "诊断信息含原因/残差自由度/残差历史",
                        diag.maxResidualNode, diag.maxResidualDof);
        } else {
            ++g_fail;
            std::printf("  [FAIL] %-44s\n", "诊断信息不完整");
        }
    }

    // (e) 抛异常时，异常文本必须带诊断信息（而不是一句"未收敛"）
    {
        Model2D ms = m;
        ms.nonlinearTol = 1e-30;          // 同上，强制不收敛
        ms.nonlinearMaxIter = 5;
        ms.nonlinearLoadSteps = 1;
        bool threw = false;
        std::string msg;
        try {
            solveModel2D(ms);
        } catch (const std::exception& ex) {
            threw = true;
            msg = ex.what();
        }
        if (threw && msg.find("残差最大自由度") != std::string::npos &&
            msg.find("残差历史") != std::string::npos) {
            ++g_pass;
            std::printf("  [PASS] %-44s\n", "未收敛异常带诊断信息");
        } else {
            ++g_fail;
            std::printf("  [FAIL] %-44s threw=%d msg=%.120s\n",
                        "未收敛异常带诊断信息", static_cast<int>(threw), msg.c_str());
        }
    }
}

void testSolverReuse() {
    std::printf("\n[16] 求解器复用（analyze 一次 / factorize 多次）\n");

    const int n = 4;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({n + 1, 2, 0.0});
    m.loads.push_back({3, 2, -P});

    // 同一结构、不同数值（模拟徐变折减 / 阶段推进 / Newton 迭代）
    const Assembled2D a1 = assembleModel2DLinear(m);

    Model2D m2 = m;
    for (auto& e : m2.elements) e.E *= 0.5;      // 数值变了，结构没变
    const Assembled2D a2 = assembleModel2DLinear(m2);

    ReusableSolver rs(SolverType::SimplicialLDLT);
    rs.factorizeReuse(a1.K);
    const DenseVec u1 = rs.solve(a1.F);
    rs.factorizeReuse(a2.K);
    const DenseVec u2 = rs.solve(a2.F);

    if (rs.analyzeCount() == 1 && rs.factorizeCount() == 2) {
        ++g_pass;
        std::printf("  [PASS] %-44s analyze=%d factorize=%d\n",
                    "结构不变：符号分解只做一次",
                    rs.analyzeCount(), rs.factorizeCount());
    } else {
        ++g_fail;
        std::printf("  [FAIL] %-44s analyze=%d factorize=%d（期望 1 / 2）\n",
                    "结构不变：符号分解只做一次",
                    rs.analyzeCount(), rs.factorizeCount());
    }

    // 结果与一次性求解一致
    const DenseVec ref1 = solve(a1.K, a1.F, SolverType::SimplicialLDLT);
    const DenseVec ref2 = solve(a2.K, a2.F, SolverType::SimplicialLDLT);
    check("复用求解与一次性求解一致（工况1）", (u1 - ref1).norm(), 0.0, 1e-12);
    check("复用求解与一次性求解一致（工况2）", (u2 - ref2).norm(), 0.0, 1e-12);

    // 结构变化时必须重新 analyze
    Model2D m3 = m;
    Model2D::Element extra;
    extra.id = 100;
    extra.type = "BEAM";
    extra.E = E; extra.A = A; extra.I = I;
    extra.conn = {1, 3};                       // 新增单元 → 非零结构改变
    m3.elements.push_back(extra);
    const Assembled2D a3 = assembleModel2DLinear(m3);
    rs.factorizeReuse(a3.K);
    if (rs.analyzeCount() == 2 && rs.factorizeCount() == 3) {
        ++g_pass;
        std::printf("  [PASS] %-44s analyze=%d factorize=%d\n",
                    "结构变化：自动重新符号分解",
                    rs.analyzeCount(), rs.factorizeCount());
    } else {
        ++g_fail;
        std::printf("  [FAIL] %-44s analyze=%d factorize=%d（期望 2 / 3）\n",
                    "结构变化：自动重新符号分解",
                    rs.analyzeCount(), rs.factorizeCount());
    }

    // 多右端项
    DenseMat B(a1.K.rows(), 3);
    B.col(0) = a1.F;
    B.col(1) = a1.F * 2.0;
    B.col(2) = DenseVec::Zero(a1.K.rows());
    ReusableSolver rs2(SolverType::SimplicialLDLT);
    rs2.factorizeReuse(a1.K);
    const DenseMat X = rs2.solveMulti(B);
    check("多右端项 第1列 = 单右端解", (X.col(0) - u1).norm(), 0.0, 1e-12);
    check("多右端项 第2列 = 2×(单右端解)", (X.col(1) - 2.0 * u1).norm(), 0.0, 1e-12);
    check("多右端项 第3列 = 零右端 → 零解", X.col(2).norm(), 0.0, 1e-12);
}

void testBeamTemperature() {
    std::printf("\n[17] 梁温度荷载\n");
    const double alpha = 1.2e-5;  // 热膨胀系数
    const double h = 0.5;         // 梁高
    const double dT = 30.0;       // 温升 / 温差

    // 17a. 两端固定梁均匀升温：轴向被约束 → 轴力 N = -E·A·α·ΔT（受压）
    {
        Model2D m = straightBeam(L, 1, E, A, I);
        m.elements[0].alpha = alpha;
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({1, 3, 0.0});
        m.constraints.push_back({2, 1, 0.0});
        m.constraints.push_back({2, 2, 0.0});
        m.constraints.push_back({2, 3, 0.0});
        m.uniformTemp = dT;

        const ModelResult r = solveModel2D(m);
        const auto f = elementForces2D(m, r.U).front();
        check("两端固定 均匀升温 N=-EAαΔT", f.N1, -E * A * alpha * dT);
        check("两端固定 均匀升温 N2=N1", f.N2, -E * A * alpha * dT);
    }

    // 17b. 简支梁温度梯度：端弯矩应为 0，跨中反拱 |δ|=α·ΔT·L²/(8h)
    {
        const int n = 4;
        Model2D m = straightBeam(L, n, E, A, I);
        for (auto& e : m.elements) { e.alpha = alpha; e.h = h; }
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({n + 1, 2, 0.0});
        for (int e = 1; e <= n; ++e)
            m.elemTemps.push_back({e, "GRADIENT", dT});

        const ModelResult r = solveModel2D(m);
        const auto forces = elementForces2D(m, r.U);
        const double MT = E * I * alpha * dT / h;   // 温度梯度等效弯矩
        double mMax = 0.0;
        for (const auto& f : forces)
            mMax = std::max(mMax, std::max(std::abs(f.M1), std::abs(f.M2)));
        check("温度梯度 端弯矩≈0", mMax / MT, 0.0, 1e-8);

        const int mid = n / 2 + 1;
        check("温度梯度 跨中反拱 |δ|=αΔTL²/(8h)",
              std::abs(nodalDisp(m, r, mid, 2)),
              alpha * dT * L * L / (8.0 * h));
    }
}

void testTemperatureProfile() {
    std::printf("\n[31] 规范折线温度梯度（*TEMP_PROFILE + *TEMP_SECTION + 阶段）\n");
    const double h = 2.0, bw = 8.0, tw = 0.4, tf = 0.25;
    const double E_c = 3.45e10, alpha = 1.0e-5;
    const double A = bw * h - (bw - 2.0 * tw) * (h - 2.0 * tf);
    const double I = bw * h * h * h / 12.0
                   - (bw - 2.0 * tw) * std::pow(h - 2.0 * tf, 3) / 12.0;
    const double W = I / (h / 2.0);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = std::filesystem::temp_directory_path()
                    / ("fem_temp_profile_2d_" + std::to_string(stamp) + ".dat");
    {
        std::ofstream out(path);
        out << "*NODE\n1 0 0\n2 10 0\n*ET\n1 BEAM\n*MP\n1 E=" << E_c
            << " ALPX=" << alpha << " DENS=0\n*R\n1 A=" << A << " I=" << I
            << " WT=" << W << " WB=" << W << " H=" << h
            << "\n*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
               "*TEMP_SECTION\n1 0 8\n1 0.25 8\n1 0.25 0.8\n"
               "1 1.75 0.8\n1 1.75 8\n1 2.0 8\n"
               "*BOUNDARY\n1 1-3 0\n2 1-3 0\n"
               "*TEMP_PROFILE\nALL T1=14 T2=5.5 A=0.10 B=0.30 H=2.0\n*END\n";
    }
    Model2D m = readModel2D(path.string());
    std::error_code ec;
    std::filesystem::remove(path, ec);
    check("*TEMP_SECTION 解析为 6 个宽度控制点",
          m.tempSectionWidths.count(1) && m.tempSectionWidths[1].size() == 6,
          1.0, 0.0);

    // 独立于内核积分层的细网格参考（箱形实际宽度 b(z)，非 A/H 等效矩形）。
    const int nref = 200000;
    const double B0 = 0.30, dzr = B0 / nref;
    double nInt = 0.0, mInt = 0.0, nRectInt = 0.0;
    for (int i = 0; i < nref; ++i) {
        const double z = (i + 0.5) * dzr;
        const double T = z <= 0.10 ? 14.0 + (5.5 - 14.0) * z / 0.10
                                   : 5.5 * (0.30 - z) / 0.20;
        const double w = (z <= tf || z >= h - tf) ? bw : 2.0 * tw;
        nInt += w * T * dzr;
        mInt += w * T * (h / 2.0 - z) * dzr;
        nRectInt += bw * T * dzr;
    }
    const double N_th = E_c * alpha * nInt;
    const double M_th = E_c * alpha * mInt;
    const ModelResult r = solveModel2D(m);
    const auto f = elementForces2D(m, r.U).front();
    check("2D 箱形热轴力 = Eα∫b(z)T(z)dz", -f.N1, N_th, 2e-5);
    check("2D 箱形热弯矩 = Eα∫b(z)T(z)y(z)dz", -f.M1, M_th, 2e-5);

    // 反温差 -0.5：T1/T2 同乘 -0.5，N/M 同步反号减半。
    Model2D mrev = m;
    mrev.tempProfiles[0].T1 = -7.0;
    mrev.tempProfiles[0].T2 = -2.75;
    const ModelResult rrev = solveModel2D(mrev);
    const auto frev = elementForces2D(mrev, rrev.U).front();
    check("2D 反温差热轴力 = -0.5 正温差", -frev.N1, -0.5 * N_th, 2e-5);
    check("2D 反温差热弯矩 = -0.5 正温差", -frev.M1, -0.5 * M_th, 2e-5);

    // 阶段入口与顶层同口径。
    Model2D mst = m;
    Model2D::Stage st;
    st.id = 1;
    st.activate = {1};
    st.tempProfiles = m.tempProfiles;
    mst.tempProfiles.clear();
    mst.stages = {st};
    const auto srs = solveModel2DStages(mst);
    check("2D *STAGE_TEMP_PROFILE 与顶层 N 一致",
          srs.size() == 1 && !srs[0].forces.empty() ? srs[0].forces[0].N1 : 0.0,
          f.N1, 1e-9);
    check("2D *STAGE_TEMP_PROFILE 与顶层 M 一致",
          srs.size() == 1 && !srs[0].forces.empty() ? srs[0].forces[0].M1 : 0.0,
          f.M1, 1e-9);

    // 多阶段累计平衡：温度只在阶段 1 施加，阶段 2 不再写温度也应保留既有热内力。
    Model2D mcarry = m;
    mcarry.tempProfiles.clear();
    Model2D::Stage cs1, cs2;
    cs1.id = 1; cs1.activate = {1}; cs1.tempProfiles = m.tempProfiles;
    cs2.id = 2;
    mcarry.stages = {cs1, cs2};
    const auto crs = solveModel2DStages(mcarry);
    check("2D 后续阶段保留前一阶段温度梯度轴力",
          crs.size() == 2 && !crs[1].forces.empty() ? crs[1].forces[0].N1 : 0.0,
          f.N1, 1e-9);
    check("2D 后续阶段保留前一阶段温度梯度弯矩",
          crs.size() == 2 && !crs[1].forces.empty() ? crs[1].forces[0].M1 : 0.0,
          f.M1, 1e-9);

    // 无 *TEMP_SECTION 时历史等效矩形 b=A/H 仍精确可复现。
    Model2D mr = straightBeam(10.0, 2, E_c, 16.0, 8.0 * 8.0 / 12.0);
    for (auto& e : mr.elements) { e.alpha = alpha; e.h = 2.0; e.realId = 0; }
    mr.constraints = {{1, 1, 0.0}, {1, 2, 0.0}, {1, 3, 0.0},
                      {3, 1, 0.0}, {3, 2, 0.0}, {3, 3, 0.0}};
    Model2D::TempProfileSpec tp;
    tp.all = true; tp.T1 = 14.0; tp.T2 = 5.5;
    tp.A = 0.10; tp.B = 0.30; tp.H = 2.0;
    mr.tempProfiles = {tp};
    const ModelResult rr = solveModel2D(mr);
    const auto fr = elementForces2D(mr, rr.U).front();
    check("2D 无宽度剖面回退 A/H 等效矩形", -fr.N1,
          E_c * alpha * nRectInt, 2e-5);

    // 非对称 *TEMP_SECTION：弯矩参考轴为宽度剖面形心 yc，而非几何中心 H/2。
    const auto path_asym = std::filesystem::temp_directory_path()
                         / ("fem_temp_profile_asym_2d_" + std::to_string(stamp) + ".dat");
    {
        std::ofstream out(path_asym);
        out << "*NODE\n1 0 0\n2 10 0\n*ET\n1 BEAM\n*MP\n1 E=" << E_c
            << " ALPX=" << alpha << " DENS=0\n*R\n1 A=" << A << " I=" << I
            << " WT=" << W << " WB=" << W << " H=" << h
            << "\n*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n"
               "*TEMP_SECTION\n1 0 8\n1 1.0 8\n1 1.0 0.8\n1 2.0 0.8\n"
               "*BOUNDARY\n1 1-3 0\n2 1-3 0\n"
               "*TEMP_PROFILE\nALL T1=14 T2=5.5 A=0.10 B=0.30 H=2.0\n*END\n";
    }
    Model2D ma = readModel2D(path_asym.string());
    std::filesystem::remove(path_asym, ec);
    // 宽度剖面形心深度 zc = (8*1*0.5 + 0.8*1*1.5) / (8 + 0.8) = 0.590909...
    const double zc_ref = (bw * 1.0 * 0.5 + 2.0 * tw * 1.0 * 1.5) / (bw + 2.0 * tw);
    double na = 0.0, ma_c = 0.0, ma_geo = 0.0;
    for (int i = 0; i < nref; ++i) {
        const double z = (i + 0.5) * dzr;
        const double T = z <= 0.10 ? 14.0 + (5.5 - 14.0) * z / 0.10
                                   : 5.5 * (0.30 - z) / 0.20;
        const double w = z <= 1.0 ? bw : 2.0 * tw;
        na += w * T * dzr;
        ma_c += w * T * (zc_ref - z) * dzr;
        ma_geo += w * T * (h / 2.0 - z) * dzr;
    }
    const ModelResult ra = solveModel2D(ma);
    const auto fa = elementForces2D(ma, ra.U).front();
    check("2D 非对称宽度剖面热轴力 = Eα∫b(z)T(z)dz",
          -fa.N1, E_c * alpha * na, 2e-5);
    check("2D 非对称宽度剖面热弯矩绕剖面形心 yc",
          -fa.M1, E_c * alpha * ma_c, 2e-5);
    check("2D 非对称宽度剖面热弯矩不等于绕几何中心 H/2 的参考值",
          std::abs(E_c * alpha * (ma_geo - ma_c)) > 1e5, 1.0, 0.0);
}

void testUDLSignConvention() {
    std::printf("\n[18] 均布荷载梁端力符号\n");
    const int n = 4;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({n + 1, 2, 0.0});
    for (int e = 1; e <= n; ++e)
        m.elemLoads.push_back({e, "GY", -q, -q});

    const ModelResult r = solveModel2D(m);
    const auto forces = elementForces2D(m, r.U);
    const double Mscale = q * L * L / 8.0;
    // 左端单元（单元1）的节点1端 = 左支座：M=0，V=+qL/2
    check("左支座 M1=0", forces.front().M1 / Mscale, 0.0, 1e-8);
    check("左支座 V1=+qL/2", forces.front().V1, q * L / 2.0);
    // 右端单元（单元n）的节点2端 = 右支座：M=0，V=-qL/2
    check("右支座 M2=0", forces.back().M2 / Mscale, 0.0, 1e-8);
    check("右支座 V2=-qL/2", forces.back().V2, -q * L / 2.0);
}

void testBeamPDelta() {
    std::printf("\n[19] 梁 P-Δ 几何刚度\n");
    const int n = 10;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({1, 3, 0.0});

    const double pi = 3.14159265358979323846;
    const double Pcr = pi * pi * E * I / (4.0 * L * L);
    const double P = 0.25 * Pcr;
    const double Q = 1.0e3;

    Model2D mlin = m;
    mlin.loads.push_back({n + 1, 1, -P});
    mlin.loads.push_back({n + 1, 2, -Q});
    mlin.analysisType = "LINEAR";
    const double dLin = nodalDisp(mlin, solveModel2D(mlin), n + 1, 2);

    Model2D mnl = m;
    mnl.loads.push_back({n + 1, 1, -P});
    mnl.loads.push_back({n + 1, 2, -Q});
    mnl.analysisType = "NONLINEAR";
    mnl.nonlinearLoadSteps = 4;
    const double dNl = nodalDisp(mnl, solveModel2D(mnl), n + 1, 2);

    check("挠度放大系数 ≈ 1/(1-P/Pcr)", dNl / dLin, 1.0 / (1.0 - P / Pcr), 0.03);
    if (std::abs(dNl) > std::abs(dLin)) {
        ++g_pass;
        std::printf("  [PASS] P-Δ 使挠度增大（受压软化）  dNl/dLin=%.4f\n", dNl / dLin);
    } else {
        ++g_fail;
        std::printf("  [FAIL] P-Δ 未增大挠度  dLin=%g dNl=%g\n", dLin, dNl);
    }
}

void testBeamEndRelease() {
    std::printf("\n[20] 梁端部释放（铰）\n");
    Model2D m = straightBeam(L, 1, E, A, I);
    m.elements[0].releases.push_back(5);   // 释放 j 端 θ（局部自由度 5 = 铰）
    m.constraints.push_back({1, 1, 0.0});  // 固定端 u
    m.constraints.push_back({1, 2, 0.0});  // 固定端 v
    m.constraints.push_back({1, 3, 0.0});  // 固定端 θ
    m.constraints.push_back({2, 1, 0.0});  // 铰支端 u
    m.constraints.push_back({2, 2, 0.0});  // 铰支端 v
    for (int e = 1; e <= 1; ++e)
        m.elemLoads.push_back({e, "GY", -q, -q});

    const ModelResult r = solveModel2D(m);
    const auto f = elementForces2D(m, r.U).front();
    check("固支-铰支梁 固定端 |M1|=qL²/8", std::abs(f.M1), q * L * L / 8.0);
    check("固支-铰支梁 铰端 M2=0", f.M2, 0.0, 1e-8);
}

void testBeamEndReleaseNonlinear() {
    std::printf("\n[20b] 梁端部释放 + NONLINEAR（方案 C）\n");
    // 旋转不变性 oracle：同一根固支-铰支梁，梁轴转 30°、荷载始终取局部
    // 横向（DIR=LY），局部杆端力必须逐位不变。这能同时抓住两个错：
    //   ① 方案 C 直接抛错「端部释放暂不支持 NONLINEAR」；
    //   ② 凝聚后只按 nf 个自由度投影，斜梁会装配错位。
    auto makeModel = [](double angle) {
        Model2D m = straightBeam(L, 1, E, A, I);
        m.nodes[2] = Eigen::Vector2d(L * std::cos(angle), L * std::sin(angle));
        m.elements[0].releases.push_back(5);   // j 端 θ（铰）
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({1, 3, 0.0});
        m.constraints.push_back({2, 1, 0.0});
        m.constraints.push_back({2, 2, 0.0});
        m.elemLoads.push_back({1, "LY", -q, -q});
        return m;
    };
    auto nonlinear = [](const Model2D& base) {
        Model2D m = base;
        m.analysisType = "NONLINEAR";
        m.nonlinearLoadSteps = 4;
        return solveModel2D(m);
    };

    const Model2D mh = makeModel(0.0);
    const ModelResult rh = solveModel2D(mh);
    const ModelResult rnh = nonlinear(mh);
    const auto fh = elementForces2D(mh, rh.U).front();
    const auto fnh = elementForces2D(mh, rnh.U).front();
    check("水平梁·方案C 固定端 |M1|=qL²/8", std::abs(fnh.M1), q * L * L / 8.0, 1e-6);
    check("水平梁·方案C 铰端 M2=0", fnh.M2, 0.0, 1e-8);
    check("水平梁·方案C 收敛", rnh.nonlinearConverged ? 1.0 : 0.0, 1.0);
    check("水平梁·方案C 与 LINEAR 的 M1 一致", fnh.M1, fh.M1, 1e-6);
    check("水平梁·方案C 与 LINEAR 的跨中位移一致",
          nodalDisp(mh, rnh, 2, 2), nodalDisp(mh, rh, 2, 2), 1e-5);

    const double ang = 30.0 * std::acos(-1.0) / 180.0;
    const Model2D ms = makeModel(ang);
    const ModelResult rs = solveModel2D(ms);
    const ModelResult rns = nonlinear(ms);
    const auto fs = elementForces2D(ms, rs.U).front();
    const auto fns = elementForces2D(ms, rns.U).front();
    check("斜梁·LINEAR 固定端 |M1| 旋转不变", std::abs(fs.M1), std::abs(fh.M1), 1e-6);
    check("斜梁·方案C 固定端 |M1| 旋转不变", std::abs(fns.M1), std::abs(fh.M1), 1e-6);
    check("斜梁·方案C 铰端 M2=0", fns.M2, 0.0, 1e-8);
    check("斜梁·方案C 收敛", rns.nonlinearConverged ? 1.0 : 0.0, 1.0);
    check("斜梁·方案C 与 LINEAR 的 M1 一致", fns.M1, fs.M1, 1e-6);

    // 释放 i 端 θ（局部 dof 2）：线性凝聚若只散射 nf 个自由度，编号会与
    // 全局 6 自由度错位，斜梁的 M2 必然偏离水平梁。两条路径都按完整
    // 6 自由度投影后才满足旋转不变性。
    auto makeIRelease = [](double angle) {
        Model2D m = straightBeam(L, 1, E, A, I);
        m.nodes[2] = Eigen::Vector2d(L * std::cos(angle), L * std::sin(angle));
        m.elements[0].releases.push_back(2);   // i 端 θ
        m.constraints.push_back({1, 1, 0.0});
        m.constraints.push_back({1, 2, 0.0});
        m.constraints.push_back({1, 3, 0.0});
        m.constraints.push_back({2, 1, 0.0});
        m.constraints.push_back({2, 2, 0.0});
        m.elemLoads.push_back({1, "LY", -q, -q});
        return m;
    };
    const Model2D ih = makeIRelease(0.0);
    const Model2D is = makeIRelease(ang);
    const auto fih = elementForces2D(ih, solveModel2D(ih).U).front();
    const auto fis = elementForces2D(is, solveModel2D(is).U).front();
    const ModelResult rinh = nonlinear(ih);
    const ModelResult rins = nonlinear(is);
    const auto finh = elementForces2D(ih, rinh.U).front();
    const auto fins = elementForces2D(is, rins.U).front();
    check("i端释放·LINEAR 释放端 M1=0", fih.M1, 0.0, 1e-8);
    check("i端释放·LINEAR 水平/斜梁 M2 旋转不变", fis.M2, fih.M2, 1e-6);
    check("i端释放·方案C 释放端 M1=0", finh.M1, 0.0, 1e-8);
    check("i端释放·方案C 水平/斜梁 M2 旋转不变", fins.M2, finh.M2, 1e-6);
    check("i端释放·方案C 与 LINEAR 的 M2 一致", finh.M2, fih.M2, 1e-6);
    check("i端释放·方案C 收敛", rins.nonlinearConverged ? 1.0 : 0.0, 1.0);
}

void testPrestressEquivFreeEnds() {
    std::printf("\n[20c] EQUIV 预应力·两端轴向自由（逐跨张拉）\n");
    // 连续梁的中间跨两端都不锁 dof1。旧实现直接抛错，逐跨张拉无法建模；
    // 新实现施加一对自平衡轴压力，只有本梁组受压、外围结构不背附加轴力。
    const double Ld = 10.0;
    const double Pe = 1000.0e3;
    Model2D m = straightBeam(Ld, 2, E, A, I);
    m.constraints.push_back({1, 1, 0.0});   // 只有桥台锁轴向
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({2, 2, 0.0});
    m.constraints.push_back({3, 2, 0.0});
    Model2D::Prestress ps;
    ps.elems = {2};                         // 第 2 跨：node2→node3，两端 dof1 自由
    ps.P = Pe;
    ps.loss = 1.0;
    ps.method = "EQUIV";
    m.prestresses.push_back(ps);

    processPrestress(m);
    m.prestresses.clear();                  // 等效荷载已落进 m.loads，避免二次处理

    double f2 = 0.0, f3 = 0.0;
    for (const auto& l : m.loads) {
        if (l.node == 2 && l.dof == 1) f2 += l.value;
        if (l.node == 3 && l.dof == 1) f3 += l.value;
    }
    check("两端自由·生成 +Pe/-Pe 自平衡力对", f2, Pe, 1e-9);
    check("两端自由·力对合力为零", f2 + f3, 0.0, 1e-9);

    const ModelResult r = solveModel2D(m);
    const auto fs = elementForces2D(m, r.U);
    check("本跨受压 N=-Pe", fs[1].N1, -Pe, 1e-6 * Pe);
    check("外围跨不承担附加轴力", fs[0].N1, 0.0, 1e-6 * Pe);
    check("桥台轴向反力为零", nodalReaction(m, r, 1, 1), 0.0, 1e-6 * Pe);
}

void testBeamTimoshenko() {
    std::printf("\n[21] Timoshenko 梁（剪切变形）\n");
    const double Ld = 1.0;           // 短跨深梁
    const double b = 0.1, h = 0.4;   // 矩形截面
    const double Ad = b * h;         // A
    const double Id = b * h * h * h / 12.0; // I
    const double nu = 0.3, K = 5.0 / 6.0;
    const double Pd = 1.0e6;         // 集中力

    const int n = 4;
    Model2D m = straightBeam(Ld, n, E, Ad, Id);
    for (auto& e : m.elements) { e.nu = nu; e.K = K; }
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({n + 1, 2, 0.0});
    const int mid = n / 2 + 1;
    m.loads.push_back({mid, 2, -Pd});

    const ModelResult r = solveModel2D(m);
    const double G = E / (2.0 * (1.0 + nu));
    const double As = K * Ad;
    const double exact = -Pd * Ld * Ld * Ld / (48.0 * E * Id) - Pd * Ld / (4.0 * G * As);
    check("深梁跨中挠度（含剪切）", nodalDisp(m, r, mid, 2), exact);
}

void testNaturalFrequency() {
    std::printf("\n[24] 自振频率（质量矩阵 + 特征值）\n");
    const double dens = 7850.0;
    const int n = 16;
    Model2D m = straightBeam(L, n, E, A, I);
    for (auto& e : m.elements) e.dens = dens;
    m.constraints.push_back({1, 1, 0.0});
    m.constraints.push_back({1, 2, 0.0});
    m.constraints.push_back({n + 1, 2, 0.0});

    const ModalResult2D mr = computeNaturalFrequencies2D(m, 3);
    const double rhoA = dens * A;
    const double f1 = kPi / (2.0 * L * L) * std::sqrt(E * I / rhoA);
    check("简支梁基频 f1=π/(2L²)√(EI/ρA)", mr.frequencies[0], f1, 1e-3);
    // 二阶频率应为 4 倍基频（简支梁 f_n = n²·f1）
    check("简支梁二阶频率 f2=4·f1", mr.frequencies[1], 4.0 * f1, 1e-3);
}

void testBuckling() {
    std::printf("\n[25] 线性屈曲（欧拉临界力）\n");
    const int n = 16;
    Model2D m = straightBeam(L, n, E, A, I);
    m.constraints.push_back({1, 1, 0.0});       // 左端 u=0
    m.constraints.push_back({1, 2, 0.0});       // 左端 v=0
    m.constraints.push_back({n + 1, 2, 0.0});   // 右端 v=0（滚轴）
    m.loads.push_back({n + 1, 1, -1.0});        // 参考轴压 P_ref=1

    const auto bf = computeBucklingFactors2D(m, 1);
    const double Pcr = kPi * kPi * E * I / (L * L);
    check("简支柱屈曲 Pcr=π²EI/L²", bf[0], Pcr, 1e-3);
}

void testImpactCoefficient() {
    std::printf("\n[26] 冲击系数（按基频）\n");
    check("冲击系数 f=5Hz", impactCoefficientFromFrequency(5.0),
          0.1767 * std::log(5.0) - 0.0157, 1e-12);
    check("冲击系数 f=1Hz（下限 0.05）", impactCoefficientFromFrequency(1.0), 0.05, 1e-12);
    check("冲击系数 f=20Hz（上限 0.45）", impactCoefficientFromFrequency(20.0), 0.45, 1e-12);
}

void testFiberSection() {
    std::printf("\n[27] 纤维截面模型\n");
    const double b = 0.4, h = 1.2, E = 2.0e11, alpha = 1.2e-5;
    const auto fibers = makeRectangularFibers(b, h, 40, 40, E);
    const SectionProperties p = computeSectionProperties(fibers);
    check("矩形截面 面积 A=bh", p.A, b * h, 1e-12);
    check("矩形截面 形心 cy=0", p.cy, 0.0, 1e-12);
    check("矩形截面 惯性矩 Iz=bh³/12", p.Iz, b * h * h * h / 12.0, 1e-3);
    check("矩形截面 惯性矩 Iy=hb³/12", p.Iy, h * b * b * b / 12.0, 1e-3);
    check("矩形截面 Wtop=bh²/6", p.Wtop(), b * h * h / 6.0, 1e-3);

    const double dT = 30.0;
    const SectionResultants sr = sectionTemperatureGradient(fibers, alpha, dT, h);
    check("温度梯度 Mz=EαΔT·Iz/h", sr.Mz, E * alpha * dT * p.Iz / h, 1e-3);
    check("温度梯度 N=0（对称截面）", sr.N, 0.0, 1e-9);
}

void testCompositeSection() {
    std::printf("\n[28] 组合截面（等效模量法）\n");
    const double b = 1.0, h = 1.0;
    const double Ec = 3.0e10, Es = 2.0e11;
    Section sec;
    sec.Eref = Ec;
    addRectFibers(sec.fibers, -h / 2.0, -b / 2.0, h / 2.0, b, 40, 40, Es); // 下半钢
    addRectFibers(sec.fibers, 0.0, -b / 2.0, h / 2.0, b, 40, 40, Ec);      // 上半混凝土

    const double n = Es / Ec;
    const SectionProperties p = computeTransformedProperties(sec);
    check("换算面积 A*=bh/2·(1+n)", p.A, b * h / 2.0 * (1.0 + n), 1e-3);
    const double yc = (h / 4.0) * (1.0 - n) / (1.0 + n);
    check("换算形心 cy=(h/4)(1-n)/(1+n)", p.cy, yc, 1e-3);

    // 纯轴拉 N=1：混凝土纤维 σ=N/A*，钢纤维 σ=n·N/A*（应力恢复）
    const auto sig = sectionFiberStresses(sec, 1.0, 0.0, 0.0);
    double sConcrete = 0.0, sSteel = 0.0;
    for (std::size_t i = 0; i < sec.fibers.size(); ++i) {
        if (sec.fibers[i].E == Ec) sConcrete = sig[i];
        else sSteel = sig[i];
    }
    check("混凝土纤维应力 σ=N/A*", sConcrete, 1.0 / p.A, 1e-3);
    check("钢纤维应力 σ=n·N/A*", sSteel, n / p.A, 1e-3);
}

void testVariableSection() {
    std::printf("\n[29] 变截面（沿梁长插值）\n");
    const double E = 2.0e11;
    const auto p0 = computeSectionProperties(makeRectangularFibers(0.4, 1.2, 40, 40, E));
    const auto p1 = computeSectionProperties(makeRectangularFibers(0.4, 0.8, 40, 40, E));
    VariableSection vs;
    vs.control = {{0.0, p0}, {10.0, p1}};
    const SectionProperties pm = sectionAt(vs, 5.0);
    check("变截面 中点 A=两端平均", pm.A, 0.5 * (p0.A + p1.A), 1e-12);
    check("变截面 中点 Iz=两端平均", pm.Iz, 0.5 * (p0.Iz + p1.Iz), 1e-12);
}

void testSectionIntegration() {
    std::printf("\n[30] 截面接入梁单元\n");
    const double b = 0.4, h = 1.2, E = 2.0e11;
    Section sec;
    sec.Eref = E;
    sec.fibers = makeRectangularFibers(b, h, 40, 40, E);
    const Eigen::Vector2d x0(0.0, 0.0), x1(L, 0.0);
    const EulerBeam2D beSec = beamFromSection2D(sec, x0, x1);
    const EulerBeam2D beManual{E, b * h, b * h * h * h / 12.0, x0, x1};
    check("截面梁 A=手动 A", beSec.A, b * h, 1e-12);
    check("截面梁 I=手动 I", beSec.I, b * h * h * h / 12.0, 1e-3);
    const double Kref = beManual.localStiffness().norm();
    check("截面梁刚度=手动梁刚度",
          (beSec.localStiffness() - beManual.localStiffness()).norm() / Kref, 0.0, 1e-3);
}

void testSectionNonlinear() {
    std::printf("\n[31] 截面材料非线性\n");
    const double b = 0.4, h = 1.2, E = 2.0e11, fy = 3.45e8;
    auto fibers = makeRectangularFibers(b, h, 40, 40, E);
    for (auto& f : fibers) f.mat = 0;
    Section sec;
    sec.Eref = E;
    sec.fibers = fibers;
    const std::vector<MaterialModel> mats = {{E, fy, 0.0, "STEEL"}};

    const double eps0 = 1.0e-4;
    const SectionResponse rel = sectionResponse(sec, mats, eps0, 0.0, 0.0);
    check("弹性轴拉 N=EAε0", rel.N, E * b * h * eps0, 1e-3);
    check("弹性切线 D11=EA", rel.D11, E * b * h, 1e-3);

    const double epsY = 10.0 * fy / E;
    const SectionResponse ry = sectionResponse(sec, mats, epsY, 0.0, 0.0);
    check("钢屈服后 N≈fy·A", ry.N, fy * b * h, 1e-3);

    const double kz = 1.0e-4;
    const SectionResponse rb = sectionResponse(sec, mats, 0.0, kz, 0.0);
    check("纯弯 Mz=EIz·κz", rb.Mz, E * (b * h * h * h / 12.0) * kz, 1e-3);
}

void testPrestressLosses() {
    std::printf("\n[预应力损失分项] JTG 3362-2018 第 6.2 条\n");
    PrestressLossInput in;
    in.sigmaCon = 1395.0e6;     // 0.75 fpk
    in.Ep = 1.95e11;
    in.Ec = 3.45e10;
    in.fpk = 1860.0e6;
    in.mu = 0.25;               // 预埋金属波纹管
    in.kappa = 0.0015;
    in.theta = 0.2;
    in.x = 15.0;
    in.sumDeltaL = 0.006;       // 夹片式锚具无顶压 6 mm
    in.tendonLength = 30.0;
    in.t1 = 15.0;               // 张拉时场地温度
    in.t2 = 35.0;               // 蒸汽养护时钢筋最高温度（升温 → 正损失）
    in.sigmaPc4 = 8.0e6;        // 后张分批 ΣΔσpc（示意值）
    in.psi = 1.0;               // 一次张拉
    in.zeta = 0.3;              // Ⅱ级低松弛
    in.sigmaPc6 = 8.0e6;        // 传力锚固时混凝土法向压应力（示意值）
    in.epsCs = 2.0e-4;
    in.phi = 2.0;
    in.rho = 0.005;             // ρ = (Ap+As)/A
    in.rhoPs = 1.0;
    const PrestressLossResult r = computePrestressLosses(in);

    const double alphaEp = in.Ep / in.Ec;
    const double sL1 = in.sigmaCon * (1.0 - std::exp(-(in.mu * in.theta + in.kappa * in.x)));
    const double sL2 = in.sumDeltaL / in.tendonLength * in.Ep;
    const double sL3 = 2.0 * (in.t2 - in.t1) * 1.0e6;
    const double sL4 = alphaEp * in.sigmaPc4;
    const double sPe = in.sigmaCon - sL1 - sL2 - sL4;
    const double sL5 = in.psi * in.zeta * (0.52 * sPe / in.fpk - 0.26) * sPe;
    const double sL6 = 0.9 * (in.Ep * in.epsCs + alphaEp * in.sigmaPc6 * in.phi)
                     / (1.0 + 15.0 * in.rho * in.rhoPs);
    check("σl1 摩擦", r.sigmaL1, sL1, 1e-9);
    check("σl2 锚具变形回缩", r.sigmaL2, sL2, 1e-9);
    check("σl3 温差", r.sigmaL3, sL3, 1e-9);
    check("σl4 弹性压缩", r.sigmaL4, sL4, 1e-9);
    check("σl5 松弛", r.sigmaL5, sL5, 1e-9);
    check("σl6 收缩徐变", r.sigmaL6, sL6, 1e-9);
    check("传力锚固应力 σpe", r.sigmaPe, sPe, 1e-9);
    check("有效预应力比 σpe/σcon", effectivePrestressRatio(in), sPe / in.sigmaCon, 1e-9);
    PrestressLossInput fin = in;
    fin.finalEffective = 1;
    const PrestressLossResult rFin = computePrestressLosses(fin);
    const double sPeFin = sPe - sL3 - sL5 - sL6;
    check("FINAL=1 最终有效预应力", rFin.sigmaPe, sPeFin, 1e-9);
    check("FINAL=1 有效预应力比", effectivePrestressRatio(fin),
          sPeFin / in.sigmaCon, 1e-9);

    // 先张法（6.2.6-1）：σpe = σcon - σl2（无管道摩擦，扣锚具变形/回缩）
    PrestressLossInput pre = in;
    pre.postTensioned = false;
    const PrestressLossResult rPre = computePrestressLosses(pre);
    const double sPePre = in.sigmaCon - sL2;
    check("先张法 σpe = σcon-σl2", rPre.sigmaPe, sPePre, 1e-9);
    check("先张法 σl5", rPre.sigmaL5,
          in.psi * in.zeta * (0.52 * sPePre / in.fpk - 0.26) * sPePre, 1e-9);

    // 预应力螺纹钢筋（6.2.6-2/6.2.6-3）
    PrestressLossInput bar = in;
    bar.threadedBar = true;
    bar.psi = 1.0;   // 一次张拉
    check("螺纹钢筋 σl5（一次张拉）", computePrestressLosses(bar).sigmaL5,
          0.05 * in.sigmaCon, 1e-9);
    bar.psi = 0.9;   // 超张拉
    check("螺纹钢筋 σl5（超张拉）", computePrestressLosses(bar).sigmaL5,
          0.035 * in.sigmaCon, 1e-9);
}

void testStagePrestressAgeEvolution() {
    std::printf("\n[2D 阶段预应力龄期演化] STAGEEVOL=1\n");
    auto throws = [](const auto& fn) {
        try { fn(); return false; }
        catch (const std::exception&) { return true; }
    };

    PrestressLossInput in;
    in.sigmaCon = 1395.0e6;
    in.Ep = 1.95e11;
    in.Ec = 3.45e10;
    in.fpk = 1860.0e6;
    in.tendonLength = 30.0;
    in.psi = 0.0;               // 关闭松弛，保留干净的 σl6 龄期锚点
    in.zeta = 0.3;
    in.sigmaPc6 = 8.0e6;
    in.rho = 0.005;
    in.rhoPs = 1.0;
    in.c2d = 1;
    in.finalEffective = 1;
    in.stageEvolve = 1;
    in.eps0 = 0.529e-3;
    in.phi0 = 2.0;
    in.cRh = 55.0;
    in.cH = 100.0;
    in.cT0 = 7.0;
    in.cTs = 3.0;
    in.cT = 100.0;

    const PrestressLossResult r0 = computePrestressLossesAtAge(in, 7.0, 7.0);
    check("STAGEEVOL t=t0 时 σl6=0", r0.sigmaL6, 0.0, 1e-12);
    check("STAGEEVOL t=t0 时 σpe=σcon-σl5", r0.sigmaPe,
          in.sigmaCon - r0.sigmaL5, 1e-9);
    check("STAGEEVOL t=t0 标记为附录 C 口径",
          static_cast<double>(r0.cSource), 1.0, 0.0);

    const double alphaEp = in.Ep / in.Ec;
    const double denS = 350.0 * (in.cH / 100.0) * (in.cH / 100.0);
    const double betaS = std::sqrt((100.0 - 3.0) / (denS + 100.0 - 3.0));
    const double betaS0 = std::sqrt((7.0 - 3.0) / (denS + 7.0 - 3.0));
    const double epsDev = in.eps0 * (betaS - betaS0);
    double betaH = 150.0 * (1.0 + std::pow(1.2 * 55.0 / 100.0, 18.0)) * 1.0 + 250.0;
    if (betaH > 1500.0) betaH = 1500.0;
    const double phiDev = in.phi0 * std::pow(93.0 / (betaH + 93.0), 0.3);
    const double sL6 = 0.9 * (in.Ep * epsDev + alphaEp * in.sigmaPc6 * phiDev)
                     / (1.0 + 15.0 * in.rho * in.rhoPs);
    const PrestressLossResult r100 = computePrestressLossesAtAge(in, 7.0, 100.0);
    check("STAGEEVOL t0=7→t=100 σl6 附录 C 闭式", r100.sigmaL6, sL6, 1e-9);
    check("STAGEEVOL t0=7→t=100 最终 σpe 闭式", r100.sigmaPe,
          in.sigmaCon - r100.sigmaL5 - sL6, 1e-9);
    check("STAGEEVOL 最终有效比随龄期下降",
          r100.sigmaPe / in.sigmaCon, effectivePrestressRatio(in), 1e-12);

    PrestressLossInput noFinal = in; noFinal.finalEffective = 0;
    check("STAGEEVOL 缺 FINAL=1 显式报错",
          throws([&] { computePrestressLossesAtAge(noFinal, 7.0, 100.0); })
              ? 1.0 : 0.0, 1.0, 0.0);
    PrestressLossInput noC2d = in; noC2d.c2d = 0;
    check("STAGEEVOL 缺 C2D=1 显式报错",
          throws([&] { computePrestressLossesAtAge(noC2d, 7.0, 100.0); })
              ? 1.0 : 0.0, 1.0, 0.0);
    PrestressLossInput skip = in; skip.cSkip = 1;
    check("STAGEEVOL 与 C_SKIP=1 冲突显式报错",
          throws([&] { computePrestressLossesAtAge(skip, 7.0, 100.0); })
              ? 1.0 : 0.0, 1.0, 0.0);
    check("STAGEEVOL 非正龄期显式报错",
          throws([&] { computePrestressLossesAtAge(in, 0.0, 100.0); })
              ? 1.0 : 0.0, 1.0, 0.0);
    check("STAGEEVOL t<t0 显式报错",
          throws([&] { computePrestressLossesAtAge(in, 7.0, 6.0); })
              ? 1.0 : 0.0, 1.0, 0.0);

    Model2D m = straightBeam(30.0, 4, 3.45e10, 1.0, 1.0);
    m.constraints = {{1, 1, 0.0}, {1, 2, 0.0}, {5, 2, 0.0}};
    m.prestressLosses[1] = in;
    Model2D::Prestress ps;
    ps.id = 1;
    ps.elems = {1, 2, 3, 4};
    ps.P = 1.0e6;
    ps.lossRef = 1;
    ps.method = "EQUIV";
    Model2D::Stage s1;
    s1.id = 1;
    s1.activate = {1, 2, 3, 4};
    s1.time = 7.0;
    s1.prestresses = {ps};
    Model2D::Stage s2;
    s2.id = 2;
    s2.time = 100.0;
    m.stages = {s1, s2};

    const auto sr = solveModel2DStages(m);
    check("STAGEEVOL 阶段1 轴力为 t0 即时值",
          sr[0].forces[0].N1, -1.0e6, 1e-9);
    check("STAGEEVOL 阶段1 明细 σl6=0",
          sr[0].prestressLossDetails.empty() ? -1.0 :
              std::get<1>(sr[0].prestressLossDetails[0]).sigmaL6, 0.0, 1e-12);
    check("STAGEEVOL 阶段2 轴力按 t=100 演化",
          sr[1].forces[0].N1, -1.0e6 * r100.sigmaPe / in.sigmaCon, 1e-9);
    check("STAGEEVOL 阶段2 后续单元轴力一致",
          sr[1].forces[3].N1, -1.0e6 * r100.sigmaPe / in.sigmaCon, 1e-9);
    check("STAGEEVOL 两阶段均输出当前状态历史",
          sr[0].prestressStates.size() == 1 && sr[1].prestressStates.size() == 1
              ? 1.0 : 0.0, 1.0, 0.0);
    check("STAGEEVOL 阶段2 状态 Pe",
          sr[1].prestressStates.empty() ? -1.0
              : sr[1].prestressStates[0].Pe,
          1.0e6 * r100.sigmaPe / in.sigmaCon, 1e-9);
    check("STAGEEVOL 阶段2 状态 t0/t 与稳定束键",
          !sr[1].prestressStates.empty()
              && sr[1].prestressStates[0].tensionStage == 1
              && std::abs(sr[1].prestressStates[0].t0 - 7.0) < 1e-12
              && std::abs(sr[1].prestressStates[0].t - 100.0) < 1e-12
              ? 1.0 : 0.0, 1.0, 0.0);
    check("STAGEEVOL 阶段2 状态 σl6 与龄期闭式一致",
          sr[1].prestressStates.empty() ? -1.0
              : sr[1].prestressStates[0].detail.sigmaL6,
          sL6, 1e-9);

    // 原始模型绕过 BridgeStudio：第一段 TIME=100 且尚无束，第二段 TIME=7 张拉，
    // 也必须被全局不倒退检查拦截。
    Model2D mback = m;
    Model2D::Stage b1 = s1;
    b1.prestresses.clear();
    b1.time = 100.0;
    Model2D::Stage b2 = s1;
    b2.id = 2;
    b2.time = 7.0;
    Model2D::Stage b3 = s2;
    b3.id = 3;
    b3.time = 50.0;
    mback.stages = {b1, b2, b3};
    check("STAGEEVOL 原始输入 TIME 全局倒退显式报错",
          throws([&] { solveModel2DStages(mback); }) ? 1.0 : 0.0, 1.0, 0.0);

    // 已张拉束在后续阶段改变两端轴向约束时，当前增量等效荷载口径不再成立。
    Model2D mcon = m;
    mcon.stages[1].addedConstraints.push_back({5, 1, 0.0});
    check("STAGEEVOL 演化期间改变轴向约束显式报错",
          throws([&] { solveModel2DStages(mcon); }) ? 1.0 : 0.0, 1.0, 0.0);

    // STAGEEVOL=1 与放张/重新激活联动：保持首次张拉 t0；放张期间仍按
    // 当前阶段 TIME 更新理论龄期状态，但不向结构追加预应力增量荷载；
    // 重新激活按当前龄期有效力恢复。
    Model2D ml = m;
    Model2D::Stage l1 = s1;
    Model2D::Stage l2;
    l2.id = 2; l2.time = 100.0; l2.prestressRelease = {{1, 1}};
    Model2D::Stage l3;
    l3.id = 3; l3.time = 200.0; l3.prestressReactivate = {{1, 1}};
    ml.stages = {l1, l2, l3};
    const auto rl = solveModel2DStages(ml);
    const PrestressLossResult r200 = computePrestressLossesAtAge(in, 7.0, 200.0);
    const double ratio100 = r100.sigmaPe / in.sigmaCon;
    const double ratio200 = r200.sigmaPe / in.sigmaCon;
    check("STAGEEVOL+生命周期 三阶段均返回结果",
          rl.size() == 3 ? 1.0 : 0.0, 1.0, 0.0);
    check("STAGEEVOL+生命周期 阶段1 轴力为 t0 即时值",
          rl[0].forces[0].N1, -1.0e6, 1e-9);
    check("STAGEEVOL+生命周期 放张后结构轴力归零",
          rl[1].forces[0].N1, 0.0, 1e-8);
    check("STAGEEVOL+生命周期 放张阶段保留理论 Pe",
          rl[1].prestressStates.empty() ? -1.0
              : rl[1].prestressStates[0].Pe,
          1.0e6 * ratio100, 1e-9);
    check("STAGEEVOL+生命周期 放张阶段状态标为 inactive 且 t0/t 正确",
          !rl[1].prestressStates.empty()
              && !rl[1].prestressStates[0].active
              && std::abs(rl[1].prestressStates[0].t0 - 7.0) < 1e-12
              && std::abs(rl[1].prestressStates[0].t - 100.0) < 1e-12
              ? 1.0 : 0.0, 1.0, 0.0);
    check("STAGEEVOL+生命周期 重新激活按 t=200 有效力恢复",
          rl[2].forces[0].N1, -1.0e6 * ratio200, 1e-9);
    check("STAGEEVOL+生命周期 重新激活保持首次张拉 t0",
          !rl[2].prestressStates.empty()
              && rl[2].prestressStates[0].active
              && rl[2].prestressStates[0].tensionStage == 1
              && std::abs(rl[2].prestressStates[0].t0 - 7.0) < 1e-12
              && std::abs(rl[2].prestressStates[0].t - 200.0) < 1e-12
              ? 1.0 : 0.0, 1.0, 0.0);
    const std::string stateTxt = formatStagePrestressStateSection2D(rl);
    const auto pos1 = stateTxt.find("STAGE1 T1 P1");
    const auto pos2 = stateTxt.find("STAGE2 T1 P1");
    const auto pos3 = stateTxt.find("STAGE3 T1 P1");
    const auto end3 = stateTxt.find('\n', pos3);
    const bool seg1Clean = pos1 != std::string::npos && pos2 != std::string::npos
        && stateTxt.substr(pos1, pos2 - pos1).find("ACTIVE=0") == std::string::npos;
    const bool seg2Active = pos2 != std::string::npos && pos3 != std::string::npos
        && stateTxt.substr(pos2, pos3 - pos2).find("ACTIVE=0") != std::string::npos;
    const bool seg3Clean = pos3 != std::string::npos && end3 != std::string::npos
        && stateTxt.substr(pos3, end3 - pos3).find("ACTIVE=0") == std::string::npos;
    check("STAGEEVOL+生命周期 2D 状态段仅放张行写 ACTIVE=0",
          seg1Clean && seg2Active && seg3Clean
              ? 1.0 : 0.0, 1.0, 0.0);
}

void testStagePrestressLifecycle() {
    std::printf("\n[2D 阶段预应力生命周期] PRESTRESS_OFF / PRESTRESS_ON\n");
    auto throws = [](const auto& fn) {
        try { fn(); return false; }
        catch (const std::exception&) { return true; }
    };

    const double Ld = 10.0;
    const double Pa = 1.0e6, Pb = 0.6e6;
    const double ea = -0.35, eb = 0.20, lossB = 0.80;
    auto baseBeam = [&]() {
        Model2D m = straightBeam(Ld, 2, E, A, I);
        m.constraints = {{1, 1, 0.0}, {1, 2, 0.0}, {3, 2, 0.0}};
        return m;
    };

    // 两条程序化构造的阶段束故意保持默认 id=0：求解必须按阶段内出现顺序
    // 规范为 1、2，否则 (1,2) 会覆盖到 (1,0) 或直接找不到。
    Model2D::Prestress psA;
    psA.elems = {1, 2}; psA.P = Pa; psA.E1 = ea; psA.E2 = ea;
    psA.loss = 1.0; psA.method = "EQUIV";
    Model2D::Prestress psB;
    psB.elems = {1, 2}; psB.P = Pb; psB.E1 = eb; psB.E2 = eb;
    psB.loss = lossB; psB.method = "EQUIV";
    const double PeA = Pa, PeB = Pb * lossB;

    Model2D m = baseBeam();
    Model2D::Stage s1; s1.id = 1; s1.activate = {1, 2};
    s1.prestresses = {psA, psB};
    Model2D::Stage s2; s2.id = 2; s2.prestressRelease = {{1, 2}};
    Model2D::Stage s3; s3.id = 3; s3.prestressReactivate = {{1, 2}};
    m.stages = {s1, s2, s3};
    const auto rs = solveModel2DStages(m);
    check("生命周期·三阶段均返回阶段结果",
          static_cast<double>(rs.size()), 3.0, 0.0);
    check("生命周期·首阶段两根程序化束规范为 1/2",
          rs[0].prestressForces.size() == 2
              && rs[0].prestressForces[0].id == 1
              && rs[0].prestressForces[1].id == 2
              ? 1.0 : 0.0, 1.0, 0.0);
    check("生命周期·首阶段两束轴压叠加", rs[0].forces[0].N1, -(PeA + PeB), 1e-9);
    check("生命周期·放张第 2 束后仅剩第 1 束轴压", rs[1].forces[0].N1, -PeA, 1e-9);
    check("生命周期·重新激活后轴压恢复两束", rs[2].forces[0].N1, -(PeA + PeB), 1e-9);
    check("生命周期·放张阶段端弯矩不等于原状态",
          std::abs(rs[1].forces[0].M1 - rs[0].forces[0].M1) > 1e3 ? 1.0 : 0.0,
          1.0, 0.0);
    double dU13 = 0.0, dF13 = 0.0, normU2 = 0.0, normF2 = 0.0;
    for (std::size_t k = 0; k < rs[0].U.size() && k < rs[2].U.size(); ++k)
        dU13 = std::max(dU13, std::abs(rs[0].U(k) - rs[2].U(k)));
    for (std::size_t k = 0; k < rs[0].U.size(); ++k)
        normU2 = std::max(normU2, std::abs(rs[1].U(k)));
    dF13 = std::max(std::abs(rs[0].forces[0].M1 - rs[2].forces[0].M1),
                    std::abs(rs[0].forces[0].M2 - rs[2].forces[0].M2));
    normF2 = std::max(std::abs(rs[1].forces[0].M1), std::abs(rs[1].forces[0].M2));
    check("生命周期·重新激活恢复首阶段位移", dU13, 0.0, 1e-12);
    check("生命周期·重新激活恢复首阶段弯矩", dF13, 0.0, 1e-9);
    check("生命周期·仅剩单束时位移与全束不同",
          normU2 > 1e-9 ? 1.0 : 0.0, 1.0, 0.0);
    check("生命周期·末阶段重新激活弯矩状态正确",
          std::abs(rs[2].forces[0].M1 - rs[0].forces[0].M1) < 1e-6 ? 1.0 : 0.0,
          1.0, 0.0);

    // 放张全部束：位移、内力与无束基线完全一致。
    Model2D mrel = baseBeam();
    Model2D::Stage r1; r1.id = 1; r1.activate = {1, 2}; r1.prestresses = {psA, psB};
    Model2D::Stage r2; r2.id = 2; r2.prestressRelease = {{1, 1}, {1, 2}};
    mrel.stages = {r1, r2};
    const auto rr = solveModel2DStages(mrel);
    Model2D zero = baseBeam();
    Model2D::Stage z1; z1.id = 1; z1.activate = {1, 2};
    zero.stages = {z1};
    const auto rz = solveModel2DStages(zero);
    double dN = std::abs(rr[1].forces[0].N1), dM = std::abs(rr[1].forces[0].M1);
    double dU = 0.0;
    for (std::size_t k = 0; k < rr[1].U.size() && k < rz[0].U.size(); ++k)
        dU = std::max(dU, std::abs(rr[1].U(k) - rz[0].U(k)));
    check("生命周期·全部放张后恢复无预应力状态",
          (dN < 1e-8 && dM < 1e-6 && dU < 1e-12) ? 1.0 : 0.0, 1.0, 0.0);

    // .dat 往返：解析 PRESTRESS_OFF=/PRESTRESS_ON= 后与程序化模型同解。
    {
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        const auto path = std::filesystem::temp_directory_path()
                        / ("fem_stage_ps_lifecycle_" + std::to_string(stamp) + ".dat");
        {
            std::ofstream out(path);
            out << "*NODE\n1 0 0\n2 5 0\n3 10 0\n"
                << "*ET\n1 BEAM\n*MP\n1 E=" << E << " DENS=0\n"
                << "*R\n1 A=" << A << " I=" << I << " WT=0.01 WB=0.01\n"
                << "*TYPE,1\n*MAT,1\n*REAL,1\n*EN,1,1,2\n*EN,2,2,3\n"
                << "*BOUNDARY\n1 1-2 0\n3 2 0\n"
                << "*STAGE\n"
                << "1 ACTIVE=1,2\n"
                << "2 PRESTRESS_OFF=1:1\n"
                << "3 PRESTRESS_ON=1:1\n"
                << "*STAGE_PRESTRESS\n"
                << "1 ELEM=1,2 P=" << Pa << " F=0 E1=" << ea
                << " E2=" << ea << " LOSS=1.0\n*END\n";
        }
        Model2D mp = readModel2D(path.string());
        std::error_code ec;
        std::filesystem::remove(path, ec);
        check("生命周期·.dat 解析放张/重新激活引用",
              mp.stages.size() == 3
                  && mp.stages[1].prestressRelease.size() == 1
                  && mp.stages[1].prestressRelease[0] == std::make_pair(1, 1)
                  && mp.stages[2].prestressReactivate.size() == 1
                  && mp.stages[2].prestressReactivate[0] == std::make_pair(1, 1)
                  ? 1.0 : 0.0, 1.0, 0.0);
        const auto rp = solveModel2DStages(mp);
        check("生命周期·.dat 往返首/放张/恢复轴力",
              std::abs(rp[0].forces[0].N1 + Pa) < 1e-6
                  && std::abs(rp[1].forces[0].N1) < 1e-6
                  && std::abs(rp[2].forces[0].N1 + Pa) < 1e-6 ? 1.0 : 0.0,
              1.0, 0.0);
    }

    auto lifecycleModel = [&]() {
        Model2D mm = baseBeam();
        Model2D::Stage a; a.id = 1; a.activate = {1, 2}; a.prestresses = {psA};
        Model2D::Stage b; b.id = 2;
        mm.stages = {a, b};
        return mm;
    };
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{2, 1}};
        check("生命周期·引用未来/同阶段束报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 2}};
        check("生命周期·引用不存在束号报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 1}, {1, 1}};
        check("生命周期·同阶段重复放张报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.stages[1].prestressReactivate = {{1, 1}};
        check("生命周期·同阶段同时放张与激活报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.stages[1].deactivate = {2};
        check("生命周期·放张时束单元未激活报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        Model2D::Stage c; c.id = 3; c.prestressRelease = {{1, 1}};
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.stages.push_back(c);
        check("生命周期·连续两次放张报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressReactivate = {{1, 1}};
        check("生命周期·未放张就重新激活报错",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D nl = baseBeam();
        Model2D::Stage a; a.id = 1; a.activate = {1, 2}; a.prestresses = {psA};
        Model2D::Stage b; b.id = 2; b.prestressRelease = {{1, 1}};
        Model2D::Stage c; c.id = 3; c.prestressReactivate = {{1, 1}};
        nl.stages = {a, b, c};
        nl.analysisType = "NONLINEAR";
        nl.nonlinearLoadSteps = 2;
        const auto rn = solveModel2DStages(nl);
        double relU13 = 0.0;
        for (std::size_t k = 0; k < rn[0].U.size() && k < rn[2].U.size(); ++k)
            relU13 = std::max(relU13, std::abs(rn[0].U(k) - rn[2].U(k)));
        double u2max = 0.0;
        for (std::size_t k = 0; k < rn[1].U.size(); ++k)
            u2max = std::max(u2max, std::abs(rn[1].U(k)));
        check("生命周期·2D 非线性正装首阶段轴压",
              rn[0].forces[0].N1, -PeA, 1e-6);
        check("生命周期·2D 非线性放张后内力/位移归零",
              (std::abs(rn[1].forces[0].N1) < 1e-4
                  && std::abs(rn[1].forces[0].M1) < 1e-2
                  && u2max < 1e-9) ? 1.0 : 0.0, 1.0, 0.0);
        check("生命周期·2D 非线性重新激活恢复首阶段",
              (std::abs(rn[2].forces[0].N1 - rn[0].forces[0].N1) < 1e-4
                  && std::abs(rn[2].forces[0].M1 - rn[0].forces[0].M1) < 1e-2
                  && relU13 < 1e-7) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.analysisType = "NONLINEAR";
        bad.stages[0].prestresses[0].method = "AUTO";
        check("生命周期·2D 非线性下 AUTO 等效转 TENDON 被拒绝",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 1}};
        bad.stages[0].prestresses[0].method = "TENDON";
        bad.stages[0].prestresses[0].Ap = 1e-4;
        bad.stages[0].prestresses[0].Ep = 1.95e11;
        check("生命周期·TENDON 阶段束明确拒绝",
              throws([&] { solveModel2DStages(bad); }) ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        Model2D bad = lifecycleModel();
        bad.stages[1].prestressRelease = {{1, 1}};
        check("生命周期·2D 倒拆明确拒绝",
              throws([&] { solveModel2DStagesBackward(bad); }) ? 1.0 : 0.0,
              1.0, 0.0);
    }
}

void testStagePrestressProfile2D() {
    std::printf("\n[2D 阶段预应力逐节点 PROFILE 等效荷载]\n");
    auto throws = [](const auto& fn) {
        try { fn(); return false; }
        catch (const std::exception&) { return true; }
    };
    const double L = 30.0, E = 3.45e10, A = 1.0, I = 1.0, Pe = 1.0e6;
    auto base = [&]() {
        Model2D m = straightBeam(L, 6, E, A, I);
        m.constraints = {{1, 1, 0.0}, {1, 2, 0.0}, {7, 2, 0.0}};
        Model2D::Stage s;
        s.id = 1; s.activate = {1, 2, 3, 4, 5, 6};
        m.stages = {s};
        return m;
    };
    auto withProfile = [&](const std::vector<double>& prof) {
        Model2D m = base();
        Model2D::Prestress ps;
        ps.id = 1; ps.elems = {1, 2, 3, 4, 5, 6};
        ps.P = Pe; ps.loss = 1.0; ps.method = "EQUIV";
        ps.profile = prof;
        m.stages[0].prestresses = {ps};
        return m;
    };
    auto maxDiff = [](const DenseVec& a, const DenseVec& b) {
        double d = 0.0;
        for (Eigen::Index k = 0; k < a.size() && k < b.size(); ++k)
            d = std::max(d, std::abs(a(k) - b(k)));
        return d;
    };
    auto forceDiff = [](const std::vector<ElementForce>& a,
                        const std::vector<ElementForce>& b) {
        double d = 0.0;
        for (std::size_t k = 0; k < a.size() && k < b.size(); ++k)
            d = std::max({d, std::abs(a[k].N1 - b[k].N1),
                          std::abs(a[k].N2 - b[k].N2),
                          std::abs(a[k].V1 - b[k].V1),
                          std::abs(a[k].V2 - b[k].V2),
                          std::abs(a[k].M1 - b[k].M1),
                          std::abs(a[k].M2 - b[k].M2)});
        return d;
    };

    // 常量 PROFILE 必须与旧 E1=E2 的阶段等效荷载逐值一致。
    const std::vector<double> cprof(7, 0.4);
    Model2D mConst = base();
    Model2D::Prestress psc;
    psc.id = 1; psc.elems = {1, 2, 3, 4, 5, 6};
    psc.P = Pe; psc.loss = 1.0; psc.method = "EQUIV";
    psc.E1 = 0.4; psc.E2 = 0.4;
    mConst.stages[0].prestresses = {psc};
    const auto rc = solveModel2DStages(mConst);
    const auto rp = solveModel2DStages(withProfile(cprof));
    check("2D 常量 PROFILE 与旧 E1/E2 位移一致",
          maxDiff(rc[0].U, rp[0].U), 0.0, 1e-12);
    check("2D 常量 PROFILE 与旧 E1/E2 内力一致",
          forceDiff(rc[0].forces, rp[0].forces), 0.0, 1e-7);

    // 曲线 PROFILE：独立按逐段直线筋端点力/力矩手算节点荷载对拍。
    const std::vector<double> prof{0.0, 0.2, 0.5, 0.7, 0.5, 0.2, 0.0};
    Model2D mProf = withProfile(prof);
    Model2D mMan = base();
    std::vector<Eigen::Vector3d> acc(7, Eigen::Vector3d::Zero());
    const Eigen::Vector2d pstart = mMan.nodes.at(1);
    const Eigen::Vector2d pend = mMan.nodes.at(7);
    const double span = (pend - pstart).norm();
    const Eigen::Vector2d t = (pend - pstart) / span;
    const Eigen::Vector2d n(-t(1), t(0));
    Eigen::Vector2d fStart = Eigen::Vector2d::Zero();
    for (std::size_t k = 0; k + 1 < 7; ++k) {
        const Eigen::Vector2d p0 = mMan.nodes.at(static_cast<int>(k) + 1);
        const Eigen::Vector2d p1 = mMan.nodes.at(static_cast<int>(k) + 2);
        const Eigen::Vector2d q0 = p0 - prof[k] * n;
        const Eigen::Vector2d q1 = p1 - prof[k + 1] * n;
        const Eigen::Vector2d d = q1 - q0;
        const Eigen::Vector2d f = Pe * d / d.norm();
        const Eigen::Vector2d r0 = q0 - p0, r1 = q1 - p1;
        acc[k](0) += f(0); acc[k](1) += f(1);
        acc[k](2) += r0(0) * f(1) - r0(1) * f(0);
        acc[k + 1](0) -= f(0); acc[k + 1](1) -= f(1);
        acc[k + 1](2) += r1(0) * (-f(1)) - r1(1) * (-f(0));
        if (k == 0) fStart = f;
    }
    // 节点 1 的 dof1 固定：与旧 EQUIV 同口径去掉弦向轴力分量，保留切向分量。
    const double fp0 = fStart.dot(t);
    acc[0](0) -= fp0 * t(0);
    acc[0](1) -= fp0 * t(1);
    for (int k = 0; k < 7; ++k) {
        if (std::abs(acc[k](0)) > 1e-18)
            mMan.stages[0].loads.push_back({k + 1, 1, acc[k](0)});
        if (std::abs(acc[k](1)) > 1e-18)
            mMan.stages[0].loads.push_back({k + 1, 2, acc[k](1)});
        if (std::abs(acc[k](2)) > 1e-18)
            mMan.stages[0].loads.push_back({k + 1, 3, acc[k](2)});
    }
    const auto rProf = solveModel2DStages(mProf);
    const auto rMan = solveModel2DStages(mMan);
    check("2D 曲线 PROFILE 位移与逐段手算节点荷载一致",
          maxDiff(rProf[0].U, rMan[0].U), 0.0, 1e-11);
    check("2D 曲线 PROFILE 内力与逐段手算节点荷载一致",
          forceDiff(rProf[0].forces, rMan[0].forces), 0.0, 1e-6);
    check("2D 曲线 PROFILE 产生非零竖向变形",
          std::abs(rProf[0].U(3 * 3 + 1)) > 1e-7 ? 1.0 : 0.0, 1.0, 0.0);

    // 程序化/解析负例：点数、E/F 互斥、非有限、两端 dof1 固定。
    Model2D badLen = withProfile({0.0, 0.2, 0.5});
    check("2D 阶段 PROFILE 点数错误显式报错",
          throws([&] { (void)solveModel2DStages(badLen); }) ? 1.0 : 0.0,
          1.0, 0.0);
    Model2D badMix = withProfile(prof);
    badMix.stages[0].prestresses[0].E1 = 0.2;
    check("2D 阶段 PROFILE 与 E1/E2/F 混用显式报错",
          throws([&] { (void)solveModel2DStages(badMix); }) ? 1.0 : 0.0,
          1.0, 0.0);
    Model2D badNan = withProfile(prof);
    badNan.stages[0].prestresses[0].profile[3] = std::nan("");
    check("2D 阶段 PROFILE 非有限值显式报错",
          throws([&] { (void)solveModel2DStages(badNan); }) ? 1.0 : 0.0,
          1.0, 0.0);
    Model2D badFixed = withProfile(prof);
    badFixed.constraints.push_back({7, 1, 0.0});
    check("2D 阶段 PROFILE 两端 dof1 固定显式报错",
          throws([&] { (void)solveModel2DStages(badFixed); }) ? 1.0 : 0.0,
          1.0, 0.0);

    // STAGEEVOL=1 与 PROFILE 联动：末阶段累计位移等于按最终 Pe 一次施加。
    PrestressLossInput in;
    in.sigmaCon = 1395.0e6; in.Ep = 1.95e11; in.Ec = 3.45e10;
    in.fpk = 1860.0e6; in.tendonLength = 30.0; in.psi = 0.0;
    in.zeta = 0.3; in.sigmaPc6 = 8.0e6; in.rho = 0.005; in.rhoPs = 1.0;
    in.c2d = 1; in.finalEffective = 1; in.stageEvolve = 1;
    in.eps0 = 0.529e-3; in.phi0 = 2.0; in.cRh = 55.0; in.cH = 100.0;
    in.cT0 = 7.0; in.cTs = 3.0; in.cT = 100.0;
    Model2D mAge = withProfile(prof);
    mAge.prestressLosses[1] = in;
    mAge.stages[0].prestresses[0].lossRef = 1;
    mAge.stages[0].time = 7.0;
    Model2D::Stage s2;
    s2.id = 2; s2.time = 100.0;
    mAge.stages.push_back(s2);
    const double ratio = computePrestressLossesAtAge(
        in, 7.0, 100.0).sigmaPe / in.sigmaCon;
    Model2D mScale = withProfile(prof);
    mScale.stages[0].prestresses[0].P = Pe * ratio;
    const auto rAge = solveModel2DStages(mAge);
    const auto rScale = solveModel2DStages(mScale);
    check("2D STAGEEVOL+PROFILE 末阶段位移与最终 Pe 一致",
          maxDiff(rAge[1].U, rScale[0].U), 0.0, 1e-11);

    auto maxU = [](const DenseVec& v) {
        double d = 0.0;
        for (Eigen::Index k = 0; k < v.size(); ++k)
            d = std::max(d, std::abs(v(k)));
        return d;
    };
    auto maxForce = [](const std::vector<ElementForce>& fs) {
        double d = 0.0;
        for (const auto& f : fs)
            d = std::max({d, std::abs(f.N1), std::abs(f.N2),
                          std::abs(f.V1), std::abs(f.V2),
                          std::abs(f.M1), std::abs(f.M2)});
        return d;
    };

    // 生命周期与 PROFILE 联动：放张精确抵消同一组逐节点荷载，重新激活恢复。
    Model2D mLife = withProfile(prof);
    Model2D::Stage rel;
    rel.id = 2; rel.prestressRelease = {{1, 1}};
    Model2D::Stage reon;
    reon.id = 3; reon.prestressReactivate = {{1, 1}};
    mLife.stages.push_back(rel);
    mLife.stages.push_back(reon);
    const auto rLife = solveModel2DStages(mLife);
    check("2D PROFILE 生命周期放张后位移/内力归零",
          rLife.size() == 3 && maxU(rLife[1].U) < 1e-12
              && maxForce(rLife[1].forces) < 1e-6 ? 1.0 : 0.0,
          1.0, 0.0);
    check("2D PROFILE 生命周期重新激活恢复首阶段状态",
          rLife.size() == 3 && maxDiff(rLife[2].U, rLife[0].U) < 1e-11
              && forceDiff(rLife[2].forces, rLife[0].forces) < 1e-6 ? 1.0 : 0.0,
          1.0, 0.0);

    // STAGEEVOL + PROFILE + 生命周期：放张期间不追加龄期增量，
    // 重新激活按 t=200 当前有效力恢复，与直接施加最终 Pe 的参考一致。
    const double ratio200 = computePrestressLossesAtAge(
        in, 7.0, 200.0).sigmaPe / in.sigmaCon;
    Model2D mAgeLife = mAge;
    Model2D::Stage ageRel;
    ageRel.id = 2; ageRel.time = 100.0; ageRel.prestressRelease = {{1, 1}};
    Model2D::Stage ageOn;
    ageOn.id = 3; ageOn.time = 200.0; ageOn.prestressReactivate = {{1, 1}};
    mAgeLife.stages = {mAge.stages[0], ageRel, ageOn};
    Model2D mScale200 = withProfile(prof);
    mScale200.stages[0].prestresses[0].P = Pe * ratio200;
    const auto rAgeLife = solveModel2DStages(mAgeLife);
    const auto rScale200 = solveModel2DStages(mScale200);
    check("2D STAGEEVOL+PROFILE 生命周期放张后位移/内力归零",
          rAgeLife.size() == 3 && maxU(rAgeLife[1].U) < 1e-12
              && maxForce(rAgeLife[1].forces) < 1e-6 ? 1.0 : 0.0,
          1.0, 0.0);
    check("2D STAGEEVOL+PROFILE 生命周期重新激活按 t=200 恢复",
          rAgeLife.size() == 3 && rAgeLife[2].prestressStates.size() == 1
              && rAgeLife[2].prestressStates[0].active
              && std::abs(rAgeLife[2].prestressStates[0].t0 - 7.0) < 1e-12
              && std::abs(rAgeLife[2].prestressStates[0].t - 200.0) < 1e-12
              && maxDiff(rAgeLife[2].U, rScale200[0].U) < 1e-11
              && forceDiff(rAgeLife[2].forces, rScale200[0].forces) < 1e-6
              ? 1.0 : 0.0,
          1.0, 0.0);
    check("2D STAGEEVOL+PROFILE 生命周期放张阶段标为 inactive 且保留理论 Pe",
          rAgeLife.size() == 3 && rAgeLife[1].prestressStates.size() == 1
              && !rAgeLife[1].prestressStates[0].active
              && std::abs(rAgeLife[1].prestressStates[0].Pe
                          - Pe * computePrestressLossesAtAge(in, 7.0, 100.0)
                                .sigmaPe / in.sigmaCon) < 1e-6
              ? 1.0 : 0.0,
          1.0, 0.0);

    // 2D 非线性正装：累计荷载同样精确抵消/恢复 PROFILE 等效荷载。
    Model2D mNlLife = mLife;
    mNlLife.analysisType = "NONLINEAR";
    mNlLife.nonlinearLoadSteps = 2;
    const auto rNlLife = solveModel2DStages(mNlLife);
    check("2D 非线性 PROFILE 生命周期放张后归零",
          rNlLife.size() == 3 && maxU(rNlLife[1].U) < 1e-8
              && maxForce(rNlLife[1].forces) < 1e-3 ? 1.0 : 0.0,
          1.0, 0.0);
    check("2D 非线性 PROFILE 生命周期重新激活恢复首阶段",
          rNlLife.size() == 3 && maxDiff(rNlLife[2].U, rNlLife[0].U) < 1e-7
              && forceDiff(rNlLife[2].forces, rNlLife[0].forces) < 1e-3 ? 1.0 : 0.0,
          1.0, 0.0);

    // PROFILE + 生命周期 .dat 往返：解析后与程序化模型同解。
    {
        const auto stampL = std::chrono::steady_clock::now().time_since_epoch().count();
        const auto pathL = std::filesystem::temp_directory_path()
            / ("fem_stage_profile_life_" + std::to_string(stampL) + ".dat");
        {
            std::ofstream out(pathL);
            out << "*NODE\n1 0 0\n2 5 0\n3 10 0\n4 15 0\n5 20 0\n6 25 0\n7 30 0\n"
                << "*ET\n1 BEAM\n*MP\n1 E=" << E << " DENS=0\n"
                << "*R\n1 A=" << A << " I=" << I << " WT=0.01 WB=0.01\n"
                << "*TYPE,1\n*MAT,1\n*REAL,1\n"
                << "*EN,1,1,2\n*EN,2,2,3\n*EN,3,3,4\n*EN,4,4,5\n*EN,5,5,6\n*EN,6,6,7\n"
                << "*BOUNDARY\n1 1-2 0\n7 2 0\n"
                << "*STAGE\n1 ACTIVE=1,2,3,4,5,6\n"
                << "2 PRESTRESS_OFF=1:1\n3 PRESTRESS_ON=1:1\n"
                << "*STAGE_PRESTRESS\n"
                << "1 ELEM=1-6 P=1000000 F=0 E1=0 E2=0 LOSS=1 "
                << "PROFILE=0,0.2,0.5,0.7,0.5,0.2,0\n*END\n";
        }
        Model2D parsedLife = readModel2D(pathL.string());
        std::error_code ecL;
        std::filesystem::remove(pathL, ecL);
        const auto rParsedLife = solveModel2DStages(parsedLife);
        check("2D .dat 解析 PROFILE + 生命周期并与程序化同解",
              parsedLife.stages.size() == 3 && rParsedLife.size() == 3
                  && maxDiff(rParsedLife[2].U, rLife[2].U) < 1e-10
                  && forceDiff(rParsedLife[2].forces, rLife[2].forces) < 1e-6
                  ? 1.0 : 0.0,
              1.0, 0.0);
    }

    // .dat 解析：PROFILE 进入阶段束；混合 E1、点数不足、非有限都在解析期拒绝。
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = std::filesystem::temp_directory_path()
                    / ("fem_stage_profile_" + std::to_string(stamp) + ".dat");
    auto writeStageProfileDat = [&](const std::string& psLine) {
        std::ofstream out(path);
        out << "*NODE\n1 0 0\n2 5 0\n3 10 0\n4 15 0\n5 20 0\n6 25 0\n7 30 0\n"
            << "*ET\n1 BEAM\n*MP\n1 E=" << E << " DENS=0\n"
            << "*R\n1 A=" << A << " I=" << I << " WT=0.01 WB=0.01\n"
            << "*TYPE,1\n*MAT,1\n*REAL,1\n"
            << "*EN,1,1,2\n*EN,2,2,3\n*EN,3,3,4\n*EN,4,4,5\n*EN,5,5,6\n*EN,6,6,7\n"
            << "*BOUNDARY\n1 1-2 0\n7 2 0\n"
            << "*STAGE\n1 ACTIVE=1,2,3,4,5,6\n"
            << "*STAGE_PRESTRESS\n" << psLine << "\n*END\n";
    };
    writeStageProfileDat(
        "1 ELEM=1-6 P=1000000 F=0 E1=0 E2=0 LOSS=1 "
        "PROFILE=0,0.2,0.5,0.7,0.5,0.2,0");
    Model2D parsed = readModel2D(path.string());
    const auto rpParsed = solveModel2DStages(parsed);
    check("2D .dat 解析 *STAGE_PRESTRESS PROFILE 并与程序化同解",
          parsed.stages.size() == 1
              && parsed.stages[0].prestresses.size() == 1
              && parsed.stages[0].prestresses[0].profile.size() == 7
              && maxDiff(rpParsed[0].U, rProf[0].U) < 1e-10
              ? 1.0 : 0.0, 1.0, 0.0);
    writeStageProfileDat(
        "1 ELEM=1-6 P=1000000 F=0 E1=0.2 E2=0 LOSS=1 "
        "PROFILE=0,0.2,0.5,0.7,0.5,0.2,0");
    check("2D .dat 阶段 PROFILE 与 E1 混用解析期拒绝",
          throws([&] { Model2D bad = readModel2D(path.string()); }) ? 1.0 : 0.0,
          1.0, 0.0);
    writeStageProfileDat(
        "1 ELEM=1-6 P=1000000 F=0 E1=0 E2=0 LOSS=1 PROFILE=0,0.2");
    check("2D .dat 阶段 PROFILE 点数不足解析期拒绝",
          throws([&] { Model2D bad = readModel2D(path.string()); }) ? 1.0 : 0.0,
          1.0, 0.0);
    writeStageProfileDat(
        "1 ELEM=1-6 P=1000000 F=0 E1=0 E2=0 LOSS=1 "
        "PROFILE=0,0.2,nan,0.7,0.5,0.2,0");
    check("2D .dat 阶段 PROFILE 非有限值解析期拒绝",
          throws([&] { Model2D bad = readModel2D(path.string()); }) ? 1.0 : 0.0,
          1.0, 0.0);
    std::error_code ec;
    std::filesystem::remove(path, ec);
}

void testCodeLoadLibrary() {
    std::printf("\n[规范荷载库] JTG D60-2015\n");
    check("车道均布 qk=10.5kN/m", jtgD60LaneLoadQk(), 10500.0, 1e-12);
    check("集中力 Pk(L=5)=270kN", jtgD60LaneLoadPk(5.0), 270000.0, 1e-9);
    check("集中力 Pk(L=50)=360kN", jtgD60LaneLoadPk(50.0), 360000.0, 1e-9);
    check("集中力 Pk(L=27.5)内插", jtgD60LaneLoadPk(27.5), 315000.0, 1e-9);
    check("人群荷载 3.0kN/m²", jtgD60PedestrianLoad(), 3000.0, 1e-12);
    check("折减 1 车道=1.00", jtgD60LaneReduction(1), 1.0, 1e-12);
    check("折减 3 车道=0.78", jtgD60LaneReduction(3), 0.78, 1e-12);
    check("折减 5 车道=0.60", jtgD60LaneReduction(5), 0.60, 1e-12);
    check("折减 8 车道=0.50", jtgD60LaneReduction(8), 0.50, 1e-12);
}

} // namespace

int main() {
    setupConsoleUTF8();
    std::setvbuf(stdout, nullptr, _IONBF, 0);   // 崩溃时也能看到已输出的内容
    std::printf("========== 2D 解析解断言测试 ==========\n");
    try {
        testSimplySupportedPointLoad();
        testCantileverPointLoad();
        testSimplySupportedUDL();
        testCantileverUDL();
        testBeamSignConvention();
        testAxialBar();
        testContinuousBeam();
        testCreepAEMM();
        testNonlinearTwoBarTruss();
        testSolverReuse();
        testBeamTemperature();
        testTemperatureProfile();
        testUDLSignConvention();
        testBeamPDelta();
        testBeamEndRelease();
        testBeamEndReleaseNonlinear();
        testPrestressEquivFreeEnds();
        testBeamTimoshenko();
        testNaturalFrequency();
        testBuckling();
        testImpactCoefficient();
        testFiberSection();
        testCompositeSection();
        testVariableSection();
        testSectionIntegration();
        testSectionNonlinear();
        testPrestressLosses();
        testStagePrestressAgeEvolution();
        testStagePrestressLifecycle();
        testStagePrestressProfile2D();
        testCodeLoadLibrary();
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
