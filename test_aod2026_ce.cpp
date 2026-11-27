// test_aod2026_ce.cpp —— S8 全自由度 Lagrange 变速比 CE 回归锚点
//
// 冻结 ANSYS aod-2026 多变速比对拍的机器精度结果：位移时程关键点 + rm 序列，
// 防止未来改动破坏 solveNewmarkDynamic3D_CeVariableFull 的逐位对齐。
// 模型复刻 BridgeStudio cases/aod_2026/gen_fem_aod2026.py 的 .dat：
//   MASS m1=1000@1, m2=50@3; SPRING k1=1e5(0-1), k2=1e3(0-11); DAMP c=400(0-101);
//   CE1: ux3=rm·ux1（rm 随 |ux1| 分段 3/线性3→5/5）; CE2: ux11=3ux1; CE3: ux101=2ux1;
//   激励 F=10000·sin(2π·2·t), DT=0.02, 120 步, β=0.25250625, γ=0.505。
//
// 同时覆盖两条 P0 负例守卫：
//   1) 含非离散单元（TRUSS 等）时显式拒绝，不静默丢刚度；
//   2) CE 线性相关（鞍点秩亏）时显式检出，不静默给伪解。
//
// 退出码 0 = 全通过；非 0 = 失败（CTest 判定）。
#include "dynamic_newmark_ce_3d.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using namespace fem;

namespace {

int g_fail = 0;

void expect(const std::string& name, bool ok, const std::string& detail = "") {
    std::cout << (ok ? "  PASS  " : "  FAIL  ") << name;
    if (!detail.empty()) std::cout << "  " << detail;
    std::cout << "\n";
    if (!ok) ++g_fail;
}

bool almostEq(double a, double b, double tol) {
    return std::fabs(a - b) <= tol;
}

Model3D aod2026Model() {
    Model3D m;
    m.nodes[0] = Vec3(0, 0, 0);
    m.nodes[1] = Vec3(1, 0, 0);
    m.nodes[3] = Vec3(1, 0, 0);
    m.nodes[11] = Vec3(1, 0, 0);
    m.nodes[101] = Vec3(1, 0, 0);

    auto push = [&](int id, const std::string& t, int n1, int n2, double v) {
        Element3D e;
        e.id = id; e.type = t; e.n1 = n1; e.n2 = n2; e.edof = 1;
        if (t == "SPRING") e.springK = v;
        else if (t == "MASS") e.pointMass = v;
        else if (t == "DAMP") e.dampC = v;
        else e.inerterB = v;
        m.elements.push_back(e);
    };
    push(1, "SPRING", 0, 1, 1.0e5);
    push(2, "SPRING", 0, 11, 1.0e3);
    push(3, "MASS", 1, 1, 1000.0);
    push(4, "MASS", 3, 3, 50.0);
    push(5, "DAMP", 0, 101, 400.0);

    // 约束：node0 全约束；node1/3/11/101 只留 UX（dof1）。
    for (int d = 1; d <= 6; ++d) m.constraints.push_back({0, d, 0.0, 0.0});
    for (int n : {1, 3, 11, 101})
        for (int d = 2; d <= 6; ++d) m.constraints.push_back({n, d, 0.0, 0.0});

    m.loads.push_back({1, 1, 10000.0});

    auto addCe = [&](int id, int n1, int d1, double c1, int n2, int d2, double c2) {
        Model3D::ConstraintEquation ce;
        ce.id = id; ce.constant = 0.0;
        Model3D::ConstraintEquationTerm t1; t1.node = n1; t1.dof = d1; t1.coef = c1;
        Model3D::ConstraintEquationTerm t2; t2.node = n2; t2.dof = d2; t2.coef = c2;
        ce.terms.push_back(t1); ce.terms.push_back(t2);
        m.ces.push_back(ce);
    };
    addCe(1, 1, 1, 3.0, 3, 1, -1.0);    // ux3 = rm*ux1（rm 可变）
    addCe(2, 1, 1, 3.0, 11, 1, -1.0);   // ux11 = 3*ux1（RK=3）
    addCe(3, 1, 1, 2.0, 101, 1, -1.0);  // ux101 = 2*ux1（RC=2）
    return m;
}

NewmarkOptions3D aod2026Options() {
    NewmarkOptions3D opt;
    opt.dt = 0.02; opt.tEnd = 2.4;
    opt.beta = 0.25250625; opt.gamma = 0.505;
    opt.massMode = 0; opt.tolForce = 1e-9; opt.maxIter = 50;
    opt.loadType = 3; opt.sineCycles = 1;
    opt.ctrlNode = 1; opt.ctrlDof = 1;
    return opt;
}

CeRatioRule aod2026Rule() {
    CeRatioRule rule;
    rule.ceIndex = 0; rule.termIndex = 0;
    rule.masterNode = 1; rule.masterDof = 1;
    rule.base = 1.0;
    rule.dLo = 0.05; rule.dHi = 0.2; rule.rLo = 3.0; rule.rHi = 5.0;
    return rule;
}

}  // namespace

int main() {
    const Model3D m = aod2026Model();
    const NewmarkOptions3D opt = aod2026Options();
    const std::vector<CeRatioRule> rules{aod2026Rule()};

    std::vector<double> ratioTrace;
    NewmarkResult3D r = solveNewmarkDynamic3D_CeVariableFull(
        m, opt, rules, nullptr, &ratioTrace, 2.0, 0.0);

    expect("S8 converged", r.converged, r.error);
    expect("S8 no error", r.error.empty(), r.error);
    expect("S8 120 steps", r.steps == 120, "steps=" + std::to_string(r.steps));

    // 冻结位移关键点（来自已验证的机器精度对拍，绝对容差 1e-9 足以捕捉
    // β 精度 / 缩聚 vs 全自由度 / 数值耗散等任何真实回归）。
    const std::vector<std::pair<double, double>> refs = {
        {0.10, 1.255006867063000e-02},
        {0.20, 6.534393075824400e-02},
        {0.40, 4.370665965762600e-02},
        {0.60, -1.320096182895800e-01},
        {0.80, 5.843692762123000e-02},
        {1.00, 6.273513672310700e-02},
        {1.20, -4.265124955341900e-02},
        {1.60, -5.142977572933700e-02},
        {2.00, 1.548687739815000e-02},
        {2.40, 5.696733914865100e-02},
    };
    for (const auto& p : refs) {
        const int i = static_cast<int>(std::lround(p.first / opt.dt));
        const bool ok = i >= 0 && i < static_cast<int>(r.points.size()) &&
                        almostEq(r.points[i].ctrlDisp, p.second, 1e-9);
        const std::string detail = ok ? "" : "got=" +
            (i >= 0 && i < static_cast<int>(r.points.size())
                 ? std::to_string(r.points[i].ctrlDisp) : "OOB");
        expect("u(t=" + std::to_string(p.first) + ")", ok, detail);
    }

    double umax = 0.0;
    for (const auto& p : r.points) umax = std::max(umax, std::abs(p.ctrlDisp));
    expect("umax_abs", almostEq(umax, 1.320096182895800e-01, 1e-9),
           "umax=" + std::to_string(umax));

    // rm 起步应为 3.0（初态 u=0 → |u|<0.05）；ratioTrace[0] 是初态、[1] 是第 1 步。
    expect("rm 起步=3", ratioTrace.size() > 1 && almostEq(ratioTrace[1], 3.0, 1e-12),
           ratioTrace.size() > 1 ? "rm[1]=" + std::to_string(ratioTrace[1]) : "过短");

    // ---- P0 负例 1：非离散单元显式拒绝 ----
    {
        Model3D mBad = m;
        Element3D tr;
        tr.id = 99; tr.type = "TRUSS"; tr.n1 = 0; tr.n2 = 1;
        tr.E = 2e11; tr.A = 1.0;
        mBad.elements.push_back(tr);
        NewmarkResult3D rb = solveNewmarkDynamic3D_CeVariableFull(
            mBad, opt, rules, nullptr, nullptr, 2.0, 0.0);
        expect("非离散单元显式拒绝",
               rb.error == "unsupported_element_for_full_solver", rb.error);
    }

    // ---- P0 负例 2：CE 矛盾（系数线性相关、常数不同）→ 鞍点无解，显式检出 ----
    {
        Model3D mRank = m;
        // 把 CE2 改成与 CE1 同系数但常数不同（3·ux1 - ux3 = 5），与 CE1
        // （3·ux1 - ux3 = 0）矛盾，G 两行线性相关且约束右端不相容。
        mRank.ces[1].terms.clear();
        Model3D::ConstraintEquationTerm a; a.node = 1; a.dof = 1; a.coef = 3.0;
        Model3D::ConstraintEquationTerm b; b.node = 3; b.dof = 1; b.coef = -1.0;
        mRank.ces[1].terms.push_back(a); mRank.ces[1].terms.push_back(b);
        mRank.ces[1].constant = 5.0;
        NewmarkResult3D rr = solveNewmarkDynamic3D_CeVariableFull(
            mRank, opt, rules, nullptr, nullptr, 2.0, 0.0);
        expect("矛盾 CE 秩亏显式检出", rr.error == "ce_constraint_rank_deficient",
               rr.error);
    }

    std::cout << (g_fail == 0 ? "ALL PASS\n"
                              : "FAILURES=" + std::to_string(g_fail) + "\n");
    return g_fail == 0 ? 0 : 1;
}
