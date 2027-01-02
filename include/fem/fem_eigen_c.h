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
 * 成桥态段，可直接被 fem_eigen_3d.parse_summary 消费。
 * v1.1 增补（只增符号，ABI 主版本不变）：3D 几何非线性施工阶段求解
 * （共转列式 CR + Newton + 荷载步），与 example_3d_stage_nl.exe 共用
 * nlstage_output_3d.hpp 写出 <stem>.nlstage.txt，逐字节一致。
 * v1.2 增补（只增符号，ABI 主版本不变）：2D 线性求解
 * （readModel2D + solveModel2D + writeResult），与 example_mixed.exe
 * 同一内核入口与写出函数，产出 <stem>.result 逐字节一致；默认
 * SimplicialLDLT，与 exe 主链路一致。
 * v1.3 增补（只增符号，ABI 主版本不变）：2D 施工阶段求解
 * （readModel2D + solveModel2DStages + 阶段文本格式化），与
 * example_stage.exe 默认主链同一入口，产出 <stem>_stages.txt 逐字节一致；
 * 模型启用 *STAGE FATIGUE=1 + *FATIGUE2D 时同时给出循环退化明细
 * （[FATIGUE2D] 段，与 exe --fatigue-detail 同格式）。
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
#define FEM_EIGEN_C_VERSION_STRING "1.3.0"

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

/**
 * 进程内求解 3D 几何非线性施工阶段并写出 .nlstage.txt（v1.1 增补）。
 *
 * 与 example_3d_stage_nl 默认口径一致：loadSteps=4、maxIter=25、默认
 * tolTensionStage=1e-4，输出格式逐字节相同（共用 nlstage_output_3d.hpp）。
 * 阶段位移是每阶段全量平衡，不得跨阶段累加。
 *
 * @param dat_path      输入 .dat 路径
 * @param result_path   输出 .nlstage.txt 路径；NULL/空串时取 <dat_path>.nlstage.txt
 * @param out_diag_json 可选；非 NULL 时写入 malloc 分配的 JSON 诊断串，
 *                      含 abi_version/version/kind/converged/stages/failed_stages/
 *                      load_steps/max_iter/tol_force/tol_disp/total_iterations/
 *                      residual_first/residual_last/nodes/elements/elapsed_ms/
 *                      result_path
 * @return FEM_EIGEN_C_OK；存在未收敛阶段时仍写出结果与诊断，并返回
 *         FEM_EIGEN_C_ERR_SOLVE (3)
 */
FEM_EIGEN_C_API int fem_eigen_c_solve_3d_nonlinear(const char* dat_path,
                                                   const char* result_path,
                                                   char** out_diag_json);

/**
 * 进程内求解 2D 线性模型并写出 .result（v1.2 增补）。
 *
 * 与 example_mixed.exe 主链路一致：readModel2D + solveModel2D
 * （SimplicialLDLT）+ elementForces2D + writeResult，产出文件逐字节相同
 * （不含控制台明细与耗时打印）。非线性分析类型（*ANALYSIS NONLINEAR）
 * 的 Newton 链路不在本导出范围，保持与 exe 主口径相同的线性解。
 *
 * @param dat_path      输入 .dat 路径
 * @param result_path   输出 .result 路径；NULL/空串时取 <dat_path>.result
 * @param out_diag_json 可选；非 NULL 时写入 malloc 分配的 JSON 诊断串，
 *                      含 abi_version/version/kind/solver/nodes/elements/
 *                      dofs/max_abs_disp/elapsed_ms/result_path
 * @return FEM_EIGEN_C_OK 或上述错误码
 */
FEM_EIGEN_C_API int fem_eigen_c_solve_2d(const char* dat_path,
                                         const char* result_path,
                                         char** out_diag_json);

/**
 * 进程内求解 2D 施工阶段模型并写出阶段结果与可选的疲劳退化明细（v1.3 增补）。
 *
 * 与 example_stage.exe 默认主链同源：readModel2D → solveModel2DStages
 * （SimplicialLDLT）→ 阶段文本写出，<stem>_stages.txt 逐字节一致。模型启用
 * *STAGE FATIGUE=1 + *FATIGUE2D 时，阶段求解按 Miner 损伤折减
 * E_eff=E·(1−D)，并写出 [FATIGUE2D] 段（与 exe --fatigue-detail 同格式）。
 * 非线性分析类型不在本导出范围（与 v1.2 的 2D 线性导出同口径）。
 *
 * @param dat_path       输入 .dat 路径
 * @param stages_path    输出阶段结果路径；NULL/空串时取 <stem>_stages.txt
 * @param fatigue_path   输出疲劳明细路径；NULL 时：模型有疲劳阶段则写
 *                       <stem>.stage.fatigue.txt，无则跳过；非空时总是写出
 *                       （无疲劳阶段时写 [FATIGUE2D] ERROR=no_stage_fatigue）
 * @param out_diag_json  可选；非 NULL 时写入 malloc 分配的 JSON 诊断串，
 *                       含 abi_version/version/kind=2d_stage/solver/stages/
 *                       nodes/elements/fatigue_stages/fatigue_rows/
 *                       fatigue_max_damage/stages_path/fatigue_path/
 *                       elapsed_ms
 * @return FEM_EIGEN_C_OK 或上述错误码
 */
FEM_EIGEN_C_API int fem_eigen_c_solve_2d_stage(const char* dat_path,
                                               const char* stages_path,
                                               const char* fatigue_path,
                                               char** out_diag_json);

#ifdef __cplusplus
}
#endif

#endif /* FEM_EIGEN_C_H */
