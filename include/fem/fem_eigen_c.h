/* FEM-Eigen 稳定 C ABI（B-5）。
 *
 * 设计契约（跨 minor 版本只增不改）：
 *   - 所有符号以 fem_eigen_c_ 前缀导出，extern "C"，无 C++ 异常越过边界；
 *   - 所有输出字符串由本库以 malloc 分配，调用方必须用 fem_eigen_c_free_string 释放；
 *   - 常量字符串（版本、last_error）为库内线程局部/静态存储，调用方不得释放；
 *   - 返回码稳定：0 成功，1 参数错误，2 输入解析错误，3 求解失败，
 *     4 输出写出失败，-1 未捕获异常；
 *   - ABI 版本由 fem_eigen_c_abi_version() 返回，调用方须先校验。
 *
 * v1 范围：3D 线性阶段求解（与 example_3d_grillage.exe 同一内核入口），
 * 写出的摘要兼容 <stem>_summary.txt 的 solver info / 位移包络 / 梁内力包络 /
 * 成桥态段，可直接被 fem_eigen_3d.parse_summary 消费。2D 与非线性排 v2。
 */
#ifndef FEM_EIGEN_C_H
#define FEM_EIGEN_C_H

#include <stddef.h>

#if defined(_WIN32) && defined(FEM_EIGEN_C_BUILD)
#  define FEM_EIGEN_C_API __declspec(dllexport)
#elif defined(_WIN32)
#  define FEM_EIGEN_C_API __declspec(dllimport)
#else
#  define FEM_EIGEN_C_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

#define FEM_EIGEN_C_ABI_VERSION 1
#define FEM_EIGEN_C_VERSION_STRING "1.0.0"

#define FEM_EIGEN_C_OK 0
#define FEM_EIGEN_C_ERR_ARGUMENT 1
#define FEM_EIGEN_C_ERR_INPUT 2
#define FEM_EIGEN_C_ERR_SOLVE 3
#define FEM_EIGEN_C_ERR_OUTPUT 4
#define FEM_EIGEN_C_ERR_EXCEPTION (-1)

/** ABI 主版本号；必须为 FEM_EIGEN_C_ABI_VERSION 才可按本头调用。 */
FEM_EIGEN_C_API int fem_eigen_c_abi_version(void);

/** 语义化版本字符串（静态存储，不需释放）。 */
FEM_EIGEN_C_API const char* fem_eigen_c_version_string(void);

/** 本线程上一次错误的 UTF-8 描述（线程局部存储，不需释放）。 */
FEM_EIGEN_C_API const char* fem_eigen_c_last_error(void);

/**
 * 进程内求解 3D 模型并写出摘要。
 *
 * @param dat_path      输入 .dat 路径（UTF-8/本地编码）
 * @param summary_path  输出摘要路径（建议 <stem>_summary.txt）
 * @param out_diag_json 可选；非 NULL 时写入 malloc 分配的 JSON 诊断串，
 *                      含 abi_version/version/backend/fell_back/
 *                      fallback_reason/relative_residual/solves/dofs/
 *                      elapsed_ms/stages/nodes/elements/summary_path
 * @return FEM_EIGEN_C_OK 或上述错误码
 */
FEM_EIGEN_C_API int fem_eigen_c_solve_3d(const char* dat_path,
                                         const char* summary_path,
                                         char** out_diag_json);

/** 释放本库分配的字符串；NULL 安全。 */
FEM_EIGEN_C_API void fem_eigen_c_free_string(char* s);

#ifdef __cplusplus
}
#endif

#endif /* FEM_EIGEN_C_H */
