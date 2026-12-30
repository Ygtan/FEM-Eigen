// C ABI 表面与进程内求解冒烟测试（纯 C 调用习惯，链接 fem_eigen_c 共享库）。
#include "fem_eigen_c.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>

static int g_fail = 0;
static void check(const char* name, bool ok) {
    std::cout << (ok ? "  [PASS] " : "  [FAIL] ") << name << "\n";
    if (!ok) ++g_fail;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "用法: test_c_abi <dat_path> <summary_path>\n";
        return 2;
    }
    const std::string dat = argv[1];
    const std::string summary = argv[2];

    check("ABI 主版本为 1", fem_eigen_c_abi_version() == FEM_EIGEN_C_ABI_VERSION);
    check("版本串非空", std::strlen(fem_eigen_c_version_string()) > 0);

    char* diag = reinterpret_cast<char*>(0x1);
    check("空 dat_path 返回参数错误",
          fem_eigen_c_solve_3d(nullptr, summary.c_str(), &diag)
              == FEM_EIGEN_C_ERR_ARGUMENT);
    check("参数错误时输出指针置空", diag == nullptr);
    check("last_error 给出可读描述", std::strlen(fem_eigen_c_last_error()) > 0);

    check("不存在的 .dat 返回输入错误",
          fem_eigen_c_solve_3d("no_such_file_c_abi.dat", summary.c_str(), nullptr)
              == FEM_EIGEN_C_ERR_INPUT);

    const int rc = fem_eigen_c_solve_3d(dat.c_str(), summary.c_str(), &diag);
    check("真实 3D 模型进程内求解成功", rc == FEM_EIGEN_C_OK);
    if (rc != FEM_EIGEN_C_OK) {
        std::cerr << "last_error=" << fem_eigen_c_last_error() << "\n";
    }
    if (diag) {
        const std::string s(diag);
        check("诊断 JSON 含版本/后端/残差/自由度",
              s.find("\"abi_version\":1") != std::string::npos
                  && s.find("\"backend\":") != std::string::npos
                  && s.find("\"relative_residual\":") != std::string::npos
                  && s.find("\"dofs\":") != std::string::npos);
        fem_eigen_c_free_string(diag);
    } else {
        check("诊断 JSON 已分配", false);
    }
    fem_eigen_c_free_string(nullptr);  // NULL 安全

    std::ifstream in(summary);
    const std::string text((std::istreambuf_iterator<char>(in)),
                           std::istreambuf_iterator<char>());
    check("摘要含 solver info 与位移/内力/成桥态段",
          text.find("solver info\n") != std::string::npos
              && text.find("stage displacement envelope\n") != std::string::npos
              && text.find("beam force envelope\n") != std::string::npos
              && text.find("final stage beam force\n") != std::string::npos
              && text.find("final stage displacement\n") != std::string::npos);

    // v1.1 增补：3D 几何非线性施工阶段（可选参数，c_abi_nonlinear 用例传入）
    if (argc >= 5) {
        const std::string nlDat = argv[3];
        const std::string nlResult = argv[4];
        char* nlDiag = reinterpret_cast<char*>(0x1);
        check("非线性空 dat_path 返回参数错误",
              fem_eigen_c_solve_3d_nonlinear(nullptr, nlResult.c_str(), &nlDiag)
                  == FEM_EIGEN_C_ERR_ARGUMENT && nlDiag == nullptr);
        check("非线性不存在 .dat 返回输入错误",
              fem_eigen_c_solve_3d_nonlinear("no_such_nl_abi.dat", nullptr, nullptr)
                  == FEM_EIGEN_C_ERR_INPUT);
        const int nrc = fem_eigen_c_solve_3d_nonlinear(
            nlDat.c_str(), nlResult.c_str(), &nlDiag);
        check("真实阶段模型进程内非线性求解成功", nrc == FEM_EIGEN_C_OK);
        if (nrc != FEM_EIGEN_C_OK) {
            std::cerr << "nl last_error=" << fem_eigen_c_last_error() << "\n";
        }
        if (nlDiag) {
            const std::string s(nlDiag);
            check("非线性诊断 JSON 含收敛/阶段/Newton/残差",
                  s.find("\"abi_version\":1") != std::string::npos
                      && s.find("\"kind\":\"nonlinear_stages\"") != std::string::npos
                      && s.find("\"converged\":true") != std::string::npos
                      && s.find("\"stages\":") != std::string::npos
                      && s.find("\"total_iterations\":") != std::string::npos
                      && s.find("\"residual_worst\":") != std::string::npos);
            fem_eigen_c_free_string(nlDiag);
        } else {
            check("非线性诊断 JSON 已分配", false);
        }
        std::ifstream nin(nlResult);
        const std::string ntext((std::istreambuf_iterator<char>(nin)),
                                std::istreambuf_iterator<char>());
        check(".nlstage.txt 含阶段全量平衡与 [NEWTON] 段",
              ntext.find("NSTAGES ") != std::string::npos
                  && ntext.find("converged=1") != std::string::npos
                  && ntext.find("[NEWTON]\n") != std::string::npos
                  && ntext.find("[ENDSTAGE]\n") != std::string::npos);
    }

    std::cout << "C ABI 测试: " << (g_fail == 0 ? "PASS" : "FAIL") << "\n";
    return g_fail == 0 ? 0 : 1;
}
