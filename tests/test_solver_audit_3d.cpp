#include "fem_3d.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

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
           / ("fem_solver_audit_" + tag + "_" + std::to_string(stamp) + ".dat");
    std::ofstream out(p);
    out << body;
    return p;
}

// 悬臂梁：2 节点 12 自由度，固定端全约束，自由端也约束转角、仅 z 平动自由。
// 缩聚后端刚度 12 E Iy / L^3，解析解 u_z = -F L^3 / (12 E Iy)。
std::string cantilever() {
    return "*NODE\n"
           "1 0 0 0\n"
           "2 5 0 0\n"
           "*ET\n1 BEAM\n"
           "*MP\n1 E=200e9\n"
           "*R\n1 A=0.01 IY=1e-4 IZ=1e-4 J=1e-4\n"
           "*TYPE,1\n*MAT,1\n*REAL,1\n"
           "*EN,1,1,2\n"
           "*BOUNDARY\n1 1-6\n2 1-2\n2 4-6\n"
           "*CLOAD\n2 3 -1000\n"
           "*END\n";
}

bool close(double a, double b, double tol = 1e-10) {
    return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}
} // namespace

int main() {
    auto p = writeCase("cantilever", cantilever());
    Model3D m = readModel3D(p.string());
    const Assembled3D a = assembleModel3D(m);
    const double expected = -1000.0 * 125.0 / (12.0 * 200e9 * 1e-4);
    const int nd = a.dm.nDofs;

    // 1. 默认 LDLT 路径：诊断记录后端、自由度规模、残差与回代次数。
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    const auto uLdlt = solveModel3D(m);
    const auto sdLdlt = lastSolveDiagnostics3D();
    check(sdLdlt.backend == "SimplicialLDLT" && !sdLdlt.fellBack,
          "默认后端 SimplicialLDLT 且无回退");
    check(sdLdlt.dofs == nd && sdLdlt.solves == 1,
          "默认诊断记录实际自由度规模与回代次数");
    check(sdLdlt.relativeResidual < 1e-10, "默认诊断记录相对残差");
    check(static_cast<int>(uLdlt.size()) == nd
          && close(uLdlt[a.dm.dof(2, 2)], expected),
          "默认解与悬臂梁解析解一致");

    // 2. 显式 CHOLMOD：诊断记录 CHOLMOD 后端、无回退、自由度规模与残差，
    //    且解与默认 LDLT 逐值一致。
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
#ifdef FEM_HAS_CHOLMOD
    const auto uCholmod = solveModel3D(m, SolverType::CHOLMOD);
    const auto sdCholmod = lastSolveDiagnostics3D();
    check(sdCholmod.backend == "CHOLMOD" && !sdCholmod.fellBack,
          "显式 CHOLMOD 记录 backend=CHOLMOD 且无静默回退");
    check(sdCholmod.dofs == nd && sdCholmod.solves == 1,
          "CHOLMOD 诊断记录实际自由度规模");
    check(sdCholmod.relativeResidual < 1e-10, "CHOLMOD 诊断记录相对残差");
    double maxDiff = 0.0;
    for (std::size_t i = 0; i < uLdlt.size(); ++i)
        maxDiff = std::max(maxDiff, std::abs(uLdlt[i] - uCholmod[i]));
    check(maxDiff < 1e-10 * std::max(1.0, std::abs(expected)),
          "CHOLMOD 与 LDLT 解逐值一致");

    // 3. 阶段入口 solveModel3DStages 透传 CHOLMOD 后端。
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    (void)solveModel3DStages(m, 6, 1e-4, SolverType::CHOLMOD);
    const auto sdStages = lastSolveDiagnostics3D();
    check(sdStages.backend == "CHOLMOD" && sdStages.dofs == nd
          && sdStages.solves >= 1,
          "solveModel3DStages 透传 CHOLMOD 并记录自由度规模");
#else
    bool threwCholmod = false, threwStages = false;
    std::string whatCholmod, whatStages;
    try { (void)solveModel3D(m, SolverType::CHOLMOD); }
    catch (const std::exception& e) { threwCholmod = true; whatCholmod = e.what(); }
    try { (void)solveModel3DStages(m, 6, 1e-4, SolverType::CHOLMOD); }
    catch (const std::exception& e) { threwStages = true; whatStages = e.what(); }
    check(threwCholmod && whatCholmod.find("CHOLMOD") != std::string::npos,
          "CHOLMOD 未编入时一次性求解显式拒绝且不静默回退");
    check(threwStages && whatStages.find("CHOLMOD") != std::string::npos,
          "CHOLMOD 未编入时阶段入口显式拒绝且不静默回退");
#endif

    // 4. 可复用分解路径 Factorization3D(CHOLMOD) 与一次性求解同口径：
    //    backend / 回退标志 / 自由度规模都要如实进诊断；
    //    CHOLMOD 未编入时显式请求必须失败，不静默回退 LDLT/LU。
    SparseMat3D K(2, 2);
    K.insert(0, 0) = 2.0;
    K.insert(1, 1) = 3.0;
    K.makeCompressed();
    Eigen::VectorXd F(2);
    F << 2.0, 6.0;
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
#ifdef FEM_HAS_CHOLMOD
    Factorization3D fac(K, SolverType::CHOLMOD);
    const auto uFac = fac.solve(F);
    const auto sdFac = lastSolveDiagnostics3D();
    check(std::string(fac.usedBackend()) == "CHOLMOD" && !fac.fellBack()
          && sdFac.backend == "CHOLMOD" && sdFac.dofs == 2
          && close(uFac[0], 1.0) && close(uFac[1], 2.0),
          "Factorization3D(CHOLMOD) 后端与自由度规模如实入诊断");
#else
    bool threwFactory = false;
    std::string what;
    try {
        (void)solveSparse3D(K, F, SolverType::CHOLMOD);
    } catch (const std::exception& e) {
        threwFactory = true;
        what = e.what();
    }
    check(threwFactory && what.find("CHOLMOD") != std::string::npos,
          "CHOLMOD 未编入时显式请求失败且不静默回退");
#endif

    // 5. 诊断重置：每次求解前清空，避免上次后端/自由度污染下一次摘要。
    lastSolveDiagnostics3D() = SolveDiagnostics3D{};
    const auto sdReset = lastSolveDiagnostics3D();
    check(sdReset.dofs == 0 && sdReset.solves == 0
          && sdReset.backend == "SimplicialLDLT" && !sdReset.fellBack,
          "诊断重置清零自由度与回代计数");

    std::error_code ec;
    std::filesystem::remove(p, ec);
    std::cout << (failures ? "SOME TESTS FAILED: " : "ALL TESTS PASSED: ")
              << failures << " failure(s)\n";
    return failures ? 1 : 0;
}
