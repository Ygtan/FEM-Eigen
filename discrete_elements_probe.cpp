// discrete_elements_probe.cpp —— S1/S2：3D 离散弹簧/质量/阻尼/惯容单元自检探针
//
// 零污染：模型里没有 SPRING/MASS/DAMP/INERTER 时所有既有链不变；本探针只覆盖
// 四种新单元的解析锚点 + 文件解析（含负例），不依赖外部参考文件。
#include "dynamic_newmark_3d.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace fem;

namespace {

Vec3 xyz(double x, double y, double z) {
    Vec3 p;
    p << x, y, z;
    return p;
}

int fail(const std::string& msg) {
    std::cerr << "FAIL: " << msg << "\n";
    return 1;
}

bool closeEnough(double a, double b, double rel, double abs = 1e-12) {
    return std::abs(a - b) <= abs + rel * std::max(std::abs(a), std::abs(b));
}

Element3D springElem(int id, int n1, int n2, double k, int dof = 1) {
    Element3D e;
    e.id = id; e.type = "SPRING"; e.n1 = n1; e.n2 = n2;
    e.springK = k; e.edof = dof;
    return e;
}

Element3D massElem(int id, int node, double m, int dof = 1) {
    Element3D e;
    e.id = id; e.type = "MASS"; e.n1 = node; e.n2 = node;
    e.pointMass = m; e.edof = dof;
    return e;
}

Element3D dampElem(int id, int n1, int n2, double c, int dof = 1) {
    Element3D e;
    e.id = id; e.type = "DAMP"; e.n1 = n1; e.n2 = n2;
    e.dampC = c; e.edof = dof;
    return e;
}

Element3D inerterElem(int id, int n1, int n2, double b, int dof = 1) {
    Element3D e;
    e.id = id; e.type = "INERTER"; e.n1 = n1; e.n2 = n2;
    e.inerterB = b; e.edof = dof;
    return e;
}

void fixDofs(Model3D& m, int node, int lo, int hi) {
    for (int d = lo; d <= hi; ++d)
        m.constraints.push_back(Constraint3D{node, d, 0.0, 0.0});
}

// 静力：TRUSS 与 SPRING 并联，u = F/(EA/L + k)
int testStaticSpring() {
    Model3D m;
    m.nodes[1] = xyz(0, 0, 0);
    m.nodes[2] = xyz(1, 0, 0);
    Element3D tr;
    tr.id = 1; tr.type = "TRUSS"; tr.n1 = 1; tr.n2 = 2;
    tr.E = 1e9; tr.A = 1e-3;
    m.elements.push_back(tr);
    m.elements.push_back(springElem(2, 1, 2, 2e5));
    fixDofs(m, 1, 1, 6);
    fixDofs(m, 2, 2, 6);
    const double F = 1e6;
    m.loads.emplace_back(2, 1, F);
    const auto u = solveModel3D(m);
    const int d = buildDofMap3D(m).dof(2, 0);
    const double expected = F / (1e9 * 1e-3 / 1.0 + 2e5);
    if (!closeEnough(u[d], expected, 1e-9))
        return fail("static spring parallel: u=" + std::to_string(u[d])
                    + " expected=" + std::to_string(expected));
    std::cout << "PASS static_spring_parallel u=" << u[d] << "\n";
    return 0;
}

// 模态：接地 SPRING + MASS 点质量，f = sqrt(k/m)/(2π)
int testModalMass() {
    Model3D m;
    m.nodes[1] = xyz(0, 0, 0);
    m.nodes[2] = xyz(1, 0, 0);
    m.elements.push_back(springElem(1, 1, 2, 1000.0));
    m.elements.push_back(massElem(2, 2, 4.0));
    fixDofs(m, 1, 1, 6);
    fixDofs(m, 2, 2, 6);
    const auto r = computeNaturalFrequencies3D(m, 1);
    if (r.frequencies.empty()) return fail("modal mass: no frequency");
    constexpr double pi = 3.14159265358979323846;
    const double expected = std::sqrt(1000.0 / 4.0) / (2.0 * pi);
    if (!closeEnough(r.frequencies[0], expected, 1e-8))
        return fail("modal mass: f=" + std::to_string(r.frequencies[0])
                    + " expected=" + std::to_string(expected));
    std::cout << "PASS modal_point_mass f=" << r.frequencies[0] << "\n";
    return 0;
}

// 时程：SPRING + MASS + DAMP，阶跃荷载阻尼自由衰减闭式解
int testDampedStep() {
    Model3D m;
    m.nodes[1] = xyz(0, 0, 0);
    m.nodes[2] = xyz(1, 0, 0);
    m.elements.push_back(springElem(1, 1, 2, 100.0));
    m.elements.push_back(massElem(2, 2, 1.0));
    m.elements.push_back(dampElem(3, 1, 2, 2.0));
    fixDofs(m, 1, 1, 6);
    fixDofs(m, 2, 2, 6);
    const double F = 100.0;
    m.loads.emplace_back(2, 1, F);

    NewmarkOptions3D opt;
    opt.dt = 0.002;
    opt.tEnd = 0.5;
    opt.ctrlNode = 2;
    opt.ctrlDof = 1;
    opt.loadType = 0;
    const auto r = solveNewmarkDynamic3D(m, opt);
    if (!r.converged || r.points.empty())
        return fail("damped step: Newmark failed: " + r.error);

    constexpr double pi = 3.14159265358979323846;
    const double wn = 10.0, zeta = 0.1;
    const double wd = wn * std::sqrt(1.0 - zeta * zeta);
    const double t = r.points.back().t;
    const double expected = F / 100.0 *
        (1.0 - std::exp(-zeta * wn * t) *
         (std::cos(wd * t) + (zeta * wn / wd) * std::sin(wd * t)));
    if (!closeEnough(r.points.back().ctrlDisp, expected, 5e-3))
        return fail("damped step: u=" + std::to_string(r.points.back().ctrlDisp)
                    + " expected=" + std::to_string(expected));
    std::cout << "PASS damped_step u=" << r.points.back().ctrlDisp
              << " expected=" << expected << "\n";
    return 0;
}

// 文件解析：*ET/SPRING/MASS/DAMP + SK=/SM=/SC=/SD=，以及缺参负例
int testParse() {
    const auto dir = std::filesystem::temp_directory_path();
    const auto good = dir / "s1_discrete_good.dat";
    const auto bad = dir / "s1_discrete_bad.dat";
    const auto bad2 = dir / "s2_inerter_bad.dat";
    {
        std::ofstream out(good);
        out << "*NODE\n1 0 0 0\n2 1 0 0\n"
            << "*ET\n1 SPRING\n2 MASS\n3 DAMP\n4 INERTER\n"
            << "*TYPE,1\n*EN,1,1,2 SK=1000 SD=1\n"
            << "*TYPE,2\n*EN,2,2,2 SM=4 SD=1\n"
            << "*TYPE,3\n*EN,3,1,2 SC=5 SD=1\n"
            << "*TYPE,4\n*EN,4,1,2 BI=3 SD=1\n"
            << "*BOUNDARY\n1 1-6 0\n2 2-6 0\n"
            << "*CLOAD\n2 1 10\n";
    }
    const Model3D m = readModel3D(good.string());
    if (m.elements.size() != 4) return fail("parse: element count != 4");
    const auto& a = m.elements[0];
    const auto& b = m.elements[1];
    const auto& c = m.elements[2];
    if (a.type != "SPRING" || !closeEnough(a.springK, 1000.0, 1e-12) || a.edof != 1)
        return fail("parse: SPRING fields wrong");
    if (b.type != "MASS" || !closeEnough(b.pointMass, 4.0, 1e-12) || b.edof != 1)
        return fail("parse: MASS fields wrong");
    if (c.type != "DAMP" || !closeEnough(c.dampC, 5.0, 1e-12) || c.edof != 1)
        return fail("parse: DAMP fields wrong");
    const auto& d = m.elements[3];
    if (d.type != "INERTER" || !closeEnough(d.inerterB, 3.0, 1e-12) || d.edof != 1)
        return fail("parse: INERTER fields wrong");
    {
        std::ofstream out(bad);
        out << "*NODE\n1 0 0 0\n2 1 0 0\n"
            << "*ET\n1 SPRING\n"
            << "*TYPE,1\n*EN,1,1,2 SD=1\n";
    }
    {
        std::ofstream out(bad2);
        out << "*NODE\n1 0 0 0\n2 1 0 0\n"
            << "*ET\n1 INERTER\n"
            << "*TYPE,1\n*EN,1,1,2 SD=1\n";
    }
    bool threw = false;
    try { (void)readModel3D(bad.string()); }
    catch (const std::exception&) { threw = true; }
    if (!threw) return fail("parse negative: SPRING without SK accepted");
    threw = false;
    try { (void)readModel3D(bad2.string()); }
    catch (const std::exception&) { threw = true; }
    if (!threw) return fail("parse negative: INERTER without BI accepted");
    std::filesystem::remove(good);
    std::filesystem::remove(bad);
    std::filesystem::remove(bad2);
    std::cout << "PASS discrete_element_parse (4 fields + 2 negatives)\n";
    return 0;
}

// ---------- S2：INERTER 惯容单元 ----------

// 质量矩阵锚点：b·[[1,−1],[−1,1]] 与点质量相加
int testInerterMassMatrix() {
    Model3D m;
    m.nodes[1] = xyz(0, 0, 0);
    m.nodes[2] = xyz(1, 0, 0);
    m.elements.push_back(inerterElem(1, 1, 2, 3.0));
    m.elements.push_back(massElem(2, 2, 4.0));
    const DofMap3D dm = buildDofMap3D(m);
    const SparseMat3D M = assembleMassMatrix3D(m, dm);
    const int n1 = dm.dof(1, 0), n2 = dm.dof(2, 0);
    if (!closeEnough(M.coeff(n1, n1), 3.0, 1e-12)
        || !closeEnough(M.coeff(n2, n2), 7.0, 1e-12)
        || !closeEnough(M.coeff(n1, n2), -3.0, 1e-12)
        || !closeEnough(M.coeff(n2, n1), -3.0, 1e-12))
        return fail("inerter mass matrix: expected b[[1,-1],[-1,1]] + mass");
    std::cout << "PASS inerter_mass_matrix M11=" << M.coeff(n1, n1)
              << " M22=" << M.coeff(n2, n2) << "\n";
    return 0;
}

// 接地惯容 ≡ 附加质量：f = sqrt(k/(m+b))/(2π)
int testModalInerter() {
    Model3D m;
    m.nodes[1] = xyz(0, 0, 0);
    m.nodes[2] = xyz(1, 0, 0);
    m.elements.push_back(springElem(1, 1, 2, 1000.0));
    m.elements.push_back(inerterElem(2, 1, 2, 3.0));
    m.elements.push_back(massElem(3, 2, 4.0));
    fixDofs(m, 1, 1, 6);
    fixDofs(m, 2, 2, 6);
    const auto r = computeNaturalFrequencies3D(m, 1);
    if (r.frequencies.empty()) return fail("modal inerter: no frequency");
    constexpr double pi = 3.14159265358979323846;
    const double expected = std::sqrt(1000.0 / 7.0) / (2.0 * pi);
    if (!closeEnough(r.frequencies[0], expected, 1e-8))
        return fail("modal inerter: f=" + std::to_string(r.frequencies[0])
                    + " expected=" + std::to_string(expected));
    std::cout << "PASS modal_grounded_inerter f=" << r.frequencies[0] << "\n";
    return 0;
}

// 静力零贡献：有无 INERTER，位移逐位一致
int testStaticInerterZero() {
    auto make = [](bool withInerter) {
        Model3D mm;
        mm.nodes[1] = xyz(0, 0, 0);
        mm.nodes[2] = xyz(1, 0, 0);
        Element3D tr;
        tr.id = 1; tr.type = "TRUSS"; tr.n1 = 1; tr.n2 = 2;
        tr.E = 1e9; tr.A = 1e-3;
        mm.elements.push_back(tr);
        mm.elements.push_back(springElem(2, 1, 2, 2e5));
        if (withInerter) mm.elements.push_back(inerterElem(3, 1, 2, 50.0));
        fixDofs(mm, 1, 1, 6);
        fixDofs(mm, 2, 2, 6);
        mm.loads.emplace_back(2, 1, 1e6);
        return mm;
    };
    const auto m0 = make(false);
    const auto u0 = solveModel3D(m0);
    const auto u1 = solveModel3D(make(true));
    const int d = buildDofMap3D(m0).dof(2, 0);
    if (u0.size() != u1.size() || !closeEnough(u0[d], u1[d], 1e-12))
        return fail("static inerter: displacement changed");
    std::cout << "PASS static_inerter_zero_contribution u=" << u1[d] << "\n";
    return 0;
}

Model3D inerterDynamicModel() {
    Model3D m;
    m.nodes[1] = xyz(0, 0, 0);
    m.nodes[2] = xyz(1, 0, 0);
    m.elements.push_back(springElem(1, 1, 2, 1000.0));
    m.elements.push_back(inerterElem(2, 1, 2, 3.0));
    m.elements.push_back(massElem(3, 2, 4.0));
    m.elements.push_back(dampElem(4, 1, 2, 2.0));
    fixDofs(m, 1, 1, 6);
    fixDofs(m, 2, 2, 6);
    m.loads.emplace_back(2, 1, 1000.0);
    return m;
}

// 时程：阶跃荷载下有效质量 m+b，闭式阻尼响应
int testNewmarkInerter() {
    NewmarkOptions3D opt;
    opt.dt = 0.001;
    opt.tEnd = 1.0;
    opt.ctrlNode = 2;
    opt.ctrlDof = 1;
    opt.loadType = 0;
    const auto r = solveNewmarkDynamic3D(inerterDynamicModel(), opt);
    if (!r.converged || r.points.empty())
        return fail("Newmark inerter failed: " + r.error);
    const double meff = 7.0, k = 1000.0, c = 2.0, F = 1000.0;
    const double wn = std::sqrt(k / meff);
    const double zeta = c / (2.0 * std::sqrt(k * meff));
    const double wd = wn * std::sqrt(1.0 - zeta * zeta);
    const double t = r.points.back().t;
    const double expected = F / k *
        (1.0 - std::exp(-zeta * wn * t) *
         (std::cos(wd * t) + (zeta * wn / wd) * std::sin(wd * t)));
    if (!closeEnough(r.points.back().ctrlDisp, expected, 5e-3))
        return fail("Newmark inerter: u=" + std::to_string(r.points.back().ctrlDisp)
                    + " expected=" + std::to_string(expected));
    std::cout << "PASS newmark_inerter u=" << r.points.back().ctrlDisp
              << " expected=" << expected << "\n";
    return 0;
}

// 集中质量模式会抹掉惯容的非对角质量，必须显式拒绝
int testLumpedReject() {
    NewmarkOptions3D opt;
    opt.dt = 0.001;
    opt.tEnd = 0.1;
    opt.ctrlNode = 2;
    opt.ctrlDof = 1;
    opt.massMode = 1;
    const auto r = solveNewmarkDynamic3D(inerterDynamicModel(), opt);
    if (r.error != "inerter_requires_consistent_mass")
        return fail("lumped mass mode with INERTER not rejected: " + r.error);
    std::cout << "PASS inerter_lumped_rejected\n";
    return 0;
}

// S2 CE 对照锚点：主质量 M + 弹簧 K1，次节点弹簧 K2，两节点间惯容 b。
// 与 ANSYS 用 MASS21 + CE 约束 u3=u1−u2 实现的惯容逐项对照。
int testInerterCEReference() {
    const double M = 1.0, K1 = 1000.0, K2 = 100.0, b = 10.0;
    Model3D m;
    m.nodes[0] = xyz(0, 0, 0);
    m.nodes[1] = xyz(1, 0, 0);
    m.nodes[2] = xyz(2, 0, 0);
    m.elements.push_back(massElem(1, 1, M, 1));
    m.elements.push_back(springElem(2, 0, 1, K1, 1));
    m.elements.push_back(springElem(3, 0, 2, K2, 1));
    m.elements.push_back(inerterElem(4, 1, 2, b, 1));
    fixDofs(m, 0, 1, 6);
    fixDofs(m, 1, 2, 6);
    fixDofs(m, 2, 2, 6);

    // 2x2 闭式：M·b·ω⁴ − (K1·b + K2·M + K2·b)·ω² + K1·K2 = 0
    const double aa = M * b;
    const double bb = -(K1 * b + K2 * M + K2 * b);
    const double cc = K1 * K2;
    const double disc = bb * bb - 4.0 * aa * cc;
    if (!(disc > 0.0)) return fail("CE reference: no real eigenpair");
    const double w2lo = (-bb - std::sqrt(disc)) / (2.0 * aa);
    const double w2hi = (-bb + std::sqrt(disc)) / (2.0 * aa);
    // K2·u2 = b·(a1−a2) = −bω²(u1−u2)  ⇒  u2/u1 = −bω²/(K2−bω²)
    auto ratio = [&](double w2) { return -b * w2 / (K2 - b * w2); };
    const double rlo = ratio(w2lo), rhi = ratio(w2hi);
    constexpr double pi = 3.14159265358979323846;
    const double flo = std::sqrt(w2lo) / (2.0 * pi);
    const double fhi = std::sqrt(w2hi) / (2.0 * pi);

    const auto r = computeNaturalFrequencies3D(m, 2);
    if (r.frequencies.size() < 2 || r.modes.size() < 2)
        return fail("CE reference: modal solver returned < 2 modes");
    if (!closeEnough(r.frequencies[0], flo, 1e-8)
        || !closeEnough(r.frequencies[1], fhi, 1e-8))
        return fail("CE reference: frequencies disagree with closed form");
    const DofMap3D dm = buildDofMap3D(m);
    const int d1 = dm.dof(1, 0), d2 = dm.dof(2, 0);
    const double rr0 = r.modes[0][d2] / r.modes[0][d1];
    const double rr1 = r.modes[1][d2] / r.modes[1][d1];
    if (!closeEnough(rr0, rlo, 1e-7) || !closeEnough(rr1, rhi, 1e-7))
        return fail("CE reference: mode-shape ratio disagrees with closed form");
    if (!(std::abs(rr0) > 5.0))
        return fail("CE reference: no relative displacement amplification");

    // ANSYS CE 对照脚本读取这一行（Hz / 无量纲）。
    std::cout << "CE_REF f1=" << std::setprecision(12) << flo
              << " f2=" << fhi << " r1=" << rlo << " r2=" << rhi << "\n";
    std::cout << "PASS inerter_ce_reference f1=" << flo << " f2=" << fhi
              << " amp=" << rr0 << "\n";
    return 0;
}

// S3b：AOD 的 CE 质量放大，去掉附加弹簧/阻尼后 == 接地惯容 b = α²·m₂。
// 解析：f = sqrt(k1/(m1 + α²·m2))/(2π)。内核用 INERTER(1<->ground) 表达，
// ANSYS 对照由 cases/inerter_ce/aod_no_spring.inp 真跑提供。
int testAodGroundedInerter() {
    const double m1 = 1000.0, k1 = 100000.0, m2 = 50.0, alpha = 4.0;
    const double b = alpha * alpha * m2;   // 800 kg
    Model3D m;
    m.nodes[0] = xyz(0, 0, 0);
    m.nodes[1] = xyz(1, 0, 0);
    m.elements.push_back(massElem(1, 1, m1, 1));
    m.elements.push_back(springElem(2, 0, 1, k1, 1));
    m.elements.push_back(inerterElem(3, 0, 1, b, 1));  // 一端接地
    fixDofs(m, 0, 1, 6);
    fixDofs(m, 1, 2, 6);

    constexpr double pi = 3.14159265358979323846;
    const double expected = std::sqrt(k1 / (m1 + b)) / (2.0 * pi);
    const auto r = computeNaturalFrequencies3D(m, 1);
    if (r.frequencies.empty()) return fail("AOD grounded: no frequency");
    if (!closeEnough(r.frequencies[0], expected, 1e-10))
        return fail("AOD grounded: f=" + std::to_string(r.frequencies[0])
                    + " expected=" + std::to_string(expected));
    std::cout << "AOD_GROUNDED b=" << b << " f=" << std::setprecision(12)
              << r.frequencies[0] << "\n";
    std::cout << "PASS aod_grounded_equals_inerter f=" << r.frequencies[0] << "\n";
    return 0;
}

}  // namespace

int main() {
    setupConsoleUTF8();
    try {
        if (testParse()) return 1;
        if (testStaticSpring()) return 1;
        if (testModalMass()) return 1;
        if (testDampedStep()) return 1;
        if (testInerterMassMatrix()) return 1;
        if (testModalInerter()) return 1;
        if (testStaticInerterZero()) return 1;
        if (testNewmarkInerter()) return 1;
        if (testLumpedReject()) return 1;
        if (testInerterCEReference()) return 1;
        if (testAodGroundedInerter()) return 1;
    } catch (const std::exception& e) {
        return fail(std::string("exception: ") + e.what());
    }
    std::cout << "ALL DISCRETE ELEMENT TESTS PASS\n";
    return 0;
}
