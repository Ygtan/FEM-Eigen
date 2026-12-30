#include "fem_3d.hpp"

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
           / ("fem_input_guard_" + tag + "_" + std::to_string(stamp) + ".dat");
    std::ofstream out(p);
    out << body;
    return p;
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
    const std::string base = R"(*NODE
1 0 0 0
2 1 0 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*BOUNDARY
1 1-6 0.0
*CLOAD
2 2 -1000
*END
)";

    const auto validPath = writeCase("valid", base);
    bool valid = false;
    try {
        const Model3D m = readModel3D(validPath.string());
        valid = (m.nodes.size() == 2 && m.elements.size() == 1);
    } catch (const std::exception& e) {
        std::cerr << "valid case threw: " << e.what() << "\n";
    }
    std::error_code ec;
    std::filesystem::remove(validPath, ec);
    check(valid, "正常输入仍可读取");

    check(rejects(R"(*NODE
1 0 0 0
2 1 0 0
2 2 0 0
*ET
1 BEAM
*END
)", "重复节点编号 2"), "重复节点编号必须拒绝");

    check(rejects(R"(*NODE
1 0 0 0
2 1 0 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,1,1,2
*END
)", "重复单元编号 1"), "重复单元编号必须拒绝");

    check(rejects("*NODE\n1 nan 0 0\n*END\n", "无法解析"), "节点非有限坐标必须拒绝");
    check(rejects("*NODE\n1 inf 0 0\n*END\n", "无法解析"), "节点 Inf 坐标必须拒绝");
    check(rejects("*NODE\n1 0 0 0\n2 1 0 0\n3 2 0 0\n*FILL 1 3\n*END\n",
                  "重复定义节点 2"), "*FILL 重叠定义必须拒绝");

    // *DO 语法错误、多余/缺失 *ENDDO、非法循环体、超限展开一律失败，
    // 不再只写 stderr 警告后继续（静默少单元）。
    check(rejects("*NODE\n1 0 0 0\n2 1 0 0\n*DO BAD\n*ENDDO\n*END\n",
                  "*DO 语法应为"), "*DO 语法错误必须拒绝");
    check(rejects("*NODE\n1 0 0 0\n2 1 0 0\n*ENDDO\n*END\n",
                  "多余的 *ENDDO"), "多余 *ENDDO 必须拒绝");
    check(rejects("*NODE\n1 0 0 0\n2 1 0 0\n*DO I 1 3\n*EN,I,1,2\n*END\n",
                  "*DO 缺少匹配的 *ENDDO"), "未闭合 *DO 必须拒绝");
    check(rejects(R"(*NODE
1 0 0 0
2 1 0 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9
*TYPE,1
*MAT,1
*REAL,1
*DO I 1 2
*CLOAD,2,2,-1000
*ENDDO
*END
)", "*DO 循环体只支持 *EN"), "*DO 非法循环体必须拒绝");
    check(rejects("*NODE\n1 0 0 0\n2 1 0 0\n*DO I 1 100001\n*EN,I,1,2\n*ENDDO\n*END\n",
                  "展开次数超过上限"), "*DO 超过展开上限必须拒绝");
    check(rejects(R"(*NODE
1 0 0 0
2 1 0 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*BOUNDARY
1 1-6 0.0
*CLOAD
2 3 -1000
*STAGE
1 ACTIVE=1
*END
)", "顶层 *CLOAD"), "阶段模型顶层 *CLOAD 必须拒绝而非静默丢弃");

    // B-6 内核主线：*STAGE SECONDARY= 只接受 0/1，拒绝任意数值。
    const auto stageBody = [](const std::string& opt) {
        return std::string(R"(*NODE
1 0 0 0
2 1 0 0
*ET
1 BEAM
*MP
1 E=200e9
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*BOUNDARY
1 1-6 0.0
*STAGE
1 ACTIVE=1 )") + opt + "\n*END\n";
    };
    check(rejects(stageBody("SECONDARY=2"), "SECONDARY="),
          "*STAGE SECONDARY=2 必须拒绝而非静默当成关闭");
    {
        const auto okp = writeCase("secondary_ok", stageBody("SECONDARY=1"));
        bool ok = false;
        try {
            const auto mm = readModel3D(okp.string());
            ok = mm.stages.size() == 1 && mm.stages[0].secondary;
        } catch (const std::exception&) {}
        std::error_code ec;
        std::filesystem::remove(okp, ec);
        check(ok, "*STAGE SECONDARY=1 正确置位且不影响默认关闭");
    }
    check(rejects(stageBody("COUPLE=2"), "COUPLE="),
          "*STAGE COUPLE=2 必须拒绝而非静默当成关闭");
    {
        const auto okp = writeCase("couple_ok", stageBody("COUPLE=1"));
        bool ok = false;
        try {
            const auto mm = readModel3D(okp.string());
            ok = mm.stages.size() == 1 && mm.stages[0].couple;
        } catch (const std::exception&) {}
        std::error_code ec;
        std::filesystem::remove(okp, ec);
        check(ok, "*STAGE COUPLE=1 正确置位且不影响默认关闭");
    }

    // Factorization3D 回代后必须与一次求解同级检查残差，不能只查 NaN/Inf。
    SparseMat3D badMat(2, 2);
    badMat.insert(0, 0) = 1.0;
    badMat.insert(1, 1) = 1.0;
    badMat.makeCompressed();
    Factorization3D goodFac(badMat);
    Eigen::VectorXd badB(2);
    badB << 1.0, 1.0;
    (void)goodFac.solve(badB);
    Eigen::VectorXd wrongX(2);
    wrongX << 1.0, 50.0;
    bool residualRejected = false;
    std::string residualWhat;
    try {
        (void)solveRelativeResidual3D(badMat, badB, wrongX);
    } catch (const std::exception& e) {
        residualRejected = true;
        residualWhat = e.what();
    }
    check(residualRejected && residualWhat.find("相对残差过大") != std::string::npos,
          "失配解必须抛相对残差过大");

    // 复用分解的路径（refactorize 到零矩阵后回代）同样必须拒绝：
    // 零切线可能先触发 NaN/Inf 守卫，否则由残差守卫拦下，不允许静默放行。
    SparseMat3D zeroMat(2, 2);
    zeroMat.insert(0, 0) = 0.0;
    zeroMat.insert(1, 1) = 0.0;
    zeroMat.makeCompressed();
    Factorization3D reuseFac(badMat);
    reuseFac.refactorize(zeroMat);
    bool reuseRejected = false;
    std::string reuseWhat;
    try {
        (void)reuseFac.solve(badB);
    } catch (const std::exception& e) {
        reuseWhat = e.what();
        reuseRejected = reuseWhat.find("相对残差过大") != std::string::npos
                     || reuseWhat.find("NaN/Inf") != std::string::npos
                     || reuseWhat.find("矩阵分解失败") != std::string::npos;
    }
    check(reuseRejected, "Factorization3D::solve 回代守卫不静默放行");
    if (!reuseRejected) std::cerr << "unexpected reuse diagnostic: " << reuseWhat << "\n";
    check(lastSolveDiagnostics3D().solves >= 1
          && !lastSolveDiagnostics3D().backend.empty(),
          "求解诊断记录实际后端与次数");

    // 零刚度矩阵会使 CHOLMOD 报告 NOT_POSDEF，不能伪成功或静默换算法。
    SparseMat3D invalidMatrix(1, 1);
    invalidMatrix.insert(0, 0) = 0.0;
    invalidMatrix.makeCompressed();
    bool strictRejected = false;
    std::string strictWhat;
    try {
        Factorization3D fac(invalidMatrix, SolverType::CHOLMOD);
    } catch (const std::exception& e) {
        strictRejected = true;
        strictWhat = e.what();
    }
    check(strictRejected && strictWhat.find("拒绝静默回退") != std::string::npos,
          "显式 CHOLMOD 失败不得静默回退");

    SparseMat3D one(1, 1);
    one.insert(0, 0) = 1.0;
    one.makeCompressed();
    Factorization3D permissive(one, SolverType::SimplicialLDLT);
    try {
        permissive.compute(invalidMatrix, SolverType::CHOLMOD, true);
    } catch (const std::exception&) {
        // 两个矩阵都奇异时失败是正确行为；本断言只要求严格模式先拒绝。
    }
    check(permissive.fellBack() && !permissive.ok()
          && !permissive.fallbackReason().empty(),
          "显式允许回退仍拒绝奇异解并记录原因");

    if (failures) {
        std::cerr << failures << " input/backend guard checks failed\n";
        return 1;
    }
    std::cout << "ALL PASS — input identity and backend policy guards\n";
    return 0;
}
