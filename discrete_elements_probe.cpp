// discrete_elements_probe.cpp —— S1：3D 离散弹簧/质量/阻尼单元自检探针
//
// 零污染：模型里没有 SPRING/MASS/DAMP 时所有既有链不变；本探针只覆盖
// 三种新单元的解析锚点 + 文件解析（含负例），不依赖外部参考文件。
#include "dynamic_newmark_3d.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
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
    {
        std::ofstream out(good);
        out << "*NODE\n1 0 0 0\n2 1 0 0\n"
            << "*ET\n1 SPRING\n2 MASS\n3 DAMP\n"
            << "*TYPE,1\n*EN,1,1,2 SK=1000 SD=1\n"
            << "*TYPE,2\n*EN,2,2,2 SM=4 SD=1\n"
            << "*TYPE,3\n*EN,3,1,2 SC=5 SD=1\n"
            << "*BOUNDARY\n1 1-6 0\n2 2-6 0\n"
            << "*CLOAD\n2 1 10\n";
    }
    const Model3D m = readModel3D(good.string());
    if (m.elements.size() != 3) return fail("parse: element count != 3");
    const auto& a = m.elements[0];
    const auto& b = m.elements[1];
    const auto& c = m.elements[2];
    if (a.type != "SPRING" || !closeEnough(a.springK, 1000.0, 1e-12) || a.edof != 1)
        return fail("parse: SPRING fields wrong");
    if (b.type != "MASS" || !closeEnough(b.pointMass, 4.0, 1e-12) || b.edof != 1)
        return fail("parse: MASS fields wrong");
    if (c.type != "DAMP" || !closeEnough(c.dampC, 5.0, 1e-12) || c.edof != 1)
        return fail("parse: DAMP fields wrong");
    {
        std::ofstream out(bad);
        out << "*NODE\n1 0 0 0\n2 1 0 0\n"
            << "*ET\n1 SPRING\n"
            << "*TYPE,1\n*EN,1,1,2 SD=1\n";
    }
    bool threw = false;
    try { (void)readModel3D(bad.string()); }
    catch (const std::exception&) { threw = true; }
    if (!threw) return fail("parse negative: SPRING without SK accepted");
    std::filesystem::remove(good);
    std::filesystem::remove(bad);
    std::cout << "PASS discrete_element_parse (3 fields + 1 negative)\n";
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
    } catch (const std::exception& e) {
        return fail(std::string("exception: ") + e.what());
    }
    std::cout << "ALL DISCRETE ELEMENT TESTS PASS\n";
    return 0;
}
