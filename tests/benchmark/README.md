# `tests/benchmark/` — 外部参考值回归总索引

本目录是 **BridgeStudio 前处理 → FEM-Eigen 计算 → ANSYS 18.0 校核** 链路的
回归基线集合。与 `tests/regression/`（冻结自身输出、逐字节比对）不同，这里
冻结的是**外部软件或闭式解的参考值**，用来防「程序整体一起漂移但自身回归
仍绿」的假绿。

所有算例遵守同一套约定：

1. **单一数据源**：`.dat` / `.inp` 都由 `BridgeStudio` 的 `BridgeSpec`（2D）
   或 `ModelSpec3D`（3D）同源导出，不手工抄写两份输入。
2. **冻结证据**：真实 ANSYS 18.0 批处理跑出的 CSV / `.out` 归档在
   `cases/`，由 `build_reference*.py` 提炼成 `reference/*.json` 黄金值；
   `--check` 可随时验证黄金值与冻结 CSV 逐项一致。
3. **默认离线**：CTest 与 `run_tests.ps1` 只需本机构建的 exe，不需要
   ANSYS 许可；`--live-ansys` 在临时目录重跑 APDL 并与冻结 CSV 逐值复核，
   **不覆写**任何归档文件。
4. **每次回归都重算 FEM**：`compare_*.py` 用当前 `--bin` 下的 exe 重跑
   归档 `.dat`，先验证 FEM 能逐位复现冻结结果，再与 ANSYS 黄金值比对。

## 目录与 CTest 注册

| 目录 | CTest 名称 | 内核 / 单元 | 覆盖算例 | 黄金值项数 |
|---|---|---|---|---|
| `ansys/` | `ansys_benchmark` | 2D `example_mixed.exe` / BEAM4 | 100 m 简支梁 | 外部闭式/ANSYS 特征量 |
| `bridge/` | `bridge_benchmark` | 2D 闭式解 | 解析梁基准 | 冻结解析值 |
| `continuous_beam/` | `continuous_beam_benchmark` | 2D BEAM3 | CB01~CB05 | **84** |
| `continuous_beam_3d/` | `continuous_beam_3d_benchmark` | 3D BEAM4 / BEAM188 | CB3D01~02 | **113** |
| `cable_arch_3d/` | `cable_arch_3d_benchmark` | 3D BEAM + TRUSS 混合 | CB3D03/04/09 | **695** |
| `cable_arch_3d/` | `cable_solver_smoke` | 非线性成桥态自洽 | CB3D05 | **15** |
| `element_loads_3d/` | `element_loads_3d_benchmark` | 3D 分布荷载 / 自重 | CB3D06~08 | **3 × 366** |
| `element_loads_3d/` | `element_loads_3d_kernel_validation` | 3D 荷载内核解析守卫 | 67 组 | **67** |
| `nonlinear_ansys_3d/` | `nonlinear_ansys_3d_benchmark` | NLGEOM + LINK180 成桥态 | CB3D10 | **325** |
| `suspension_ansys_3d/` | `suspension_ansys_3d_benchmark` | 悬索桥找形（地锚/自锚） | CB3D11~12 | **292 + 282 = 574** |
| `suspension_erection_3d/` | `suspension_erection_3d_benchmark` | 自动平衡边跨 + 施工阶段 | CB3D13 | **478** |
| `cable_sag_ansys_3d/` | `cable_sag_ansys_3d_benchmark` | 索垂度 / Ernst 弹模 + `W>0` 空缆态 | CB3D14~15 | **573** |
| `beam_nl_ansys_3d/` | `beam_nl_ansys_3d_benchmark` | 共转 CR 梁大转动 / 解析几何刚度 vs `BEAM188 + NLGEOM` | CB3D16 | **1776** |
| `snap_through_ansys_3d/` | `snap_through_ansys_3d_benchmark` | 球面弧长法后屈曲 / snap-through 全过程 vs `LINK180 + ARCLEN` | CB3D17 | **1686** |
| `stable_path_3d/` | `stable_path_3d_benchmark` | B3 主链路 `STABILITY=1` opt-in vs CB3D17 冻结路径 / von Mises 闭式解析锚点 | CB3D18 | **3311** |
| `frame_postbuckling_3d/` | `frame_postbuckling_3d_benchmark` | 共转 CR 梁刚接框架（Williams toggle 型）后屈曲全过程 vs `BEAM188 + ARCLEN` / 三套独立线性刚度锚点 | CB3D19 | **12513** |
| `completion_stability_3d/` | `completion_stability_3d_benchmark` | **成桥态起点**全过程稳定：`STABASIS=COMPLETION` / `R = F0 + λ·Finc − Fint(u)` / V 形双索独立闭式 `λ(v)` 对拍 `STATIC` / `TENSION` | CB3D20（纯 FEM 侧） | **2963** |
| `completion_bridge_3d/` | `completion_bridge_3d_benchmark` | **真实双塔三跨斜拉桥**成桥态两段 vs ANSYS（step1 恒载 + step2 增量荷载；荷载控制逐子步 + `ARCLEN` 终点交叉验证）/ 同源 `L0` + `INISTATE eps` 独立锚点 | CB3D21 | **2392** |
| `completion_basis_3d/` | `completion_basis_3d_benchmark` | **第十九次 ③a**：`MODE=COMPLETION` 成桥态基准同源修复（`basisModel`）/ 跨 `MODE` 独立锚点 / 默认零污染 / CB3D13 五个 `[ERECTION*]` 段共存核对 | CB3D10、CB3D13 | **110** |
| `bridge_limit_point_3d/` | `bridge_limit_point_3d_benchmark` | **第十九次 ③a**：真实斜拉桥**越过极值点 / 下降段** FEM 球面弧长 vs ANSYS 两段 `ARCLEN`；按 `ΔUX` 插值 `λ` 逐点对拍 / 16 索 `L0` + `INISTATE` + 弦长同源锚点 | CB3D22 | **140** |
| `stage_stability_3d/` | `stage_stability_3d_benchmark` | **第二十次 ③b**：**施工阶段中间态起点**全过程稳定（`STABASIS=STAGE STAGEID=2` / `BASIS=stage_state` / `[STAGES]`）；`u0 = u_stage` + 同源 `NLStageResult3D::model`，FEM 球面弧长 vs ANSYS 两段（`st_load` 荷载控制 / `st_arc` `ARCLEN`），按 `\|ΔUY\|` 插值 `λ` 逐点对拍 / 负例 `ERROR=stage_not_found` | CB3D23 | **214** |
| `riks_stage_stability_3d/` | `riks_stage_stability_3d_benchmark` | **第二十次 Riks 闭环**：`PATHMETHOD=RIKS`（Wempner–Riks 正交轨迹，仅 STAGE 起点 opt-in）/ 闭式 `λ(v)` 逐点核验 / SPHERE 与 RIKS 同问题双方法交叉 / CB3D23 与第 26 项跨基准终点锚点 / 未知方法负例 / 当前二进制 8 文件逐字节重放 | CB3D23 + von Mises 两杆 | **63** |
| `displacement_control_3d/` | `displacement_control_3d_benchmark` | **第二十一次力学①**：位移控制（`CTRLMODE=1`，控制 DOF 位移增量驱动、λ 由线性约束唯一确定）+ Armijo 线搜索（`LINESEARCH=1`，保持位移约束、不改路径）/ 闭式 `P(v)` 逐点锚点 / 线搜索与无线搜索同路径交叉 / 细步 `λ_max→λ_cr` / 奇异控制 DOF 负例 / 当前二进制逐字节重放 | CB3D25 + von Mises 两杆 | **25** |
| `initial_imperfection_3d/` | `initial_imperfection_3d_benchmark` | **第二十一次力学②**：线性屈曲模态生成无应力初始缺陷场（`IMPERF=1` / `IMPMODE` / `IMPAMP`，`L0` 同步更新）/ 对称模态幅值→`λ_max` 单调下降 + 反对称模态对称破缺 / 独立闭式 `P(v)` 与 `λ_cr` 锚点 / `IMPMODE` 越界负例 / `IMPERF=0` 零污染 / 当前二进制逐字节重放 | von Mises 两杆 | **35** |
| `material_nonlinear_3d/` | `material_nonlinear_3d_benchmark` | **第二十一次力学③**：材料非线性接入 3D CR 梁（`MATKIND=STEEL/CONCRETE`，Gauss 纤维截面）/ 单轴应力-应变平台 + 矩形塑性铰逐阶段屈服 + 混凝土受拉开裂退出 / 弹性段纤维 vs Kl12 逐位对齐 / 独立 Python（numpy Gauss）纤维积分锚点 / 二进制逐字节重放；默认 ELASTIC 零污染 | 矩形截面纤维梁 | **491** |
| `bifurcation_switch_3d/` | `bifurcation_switch_3d_benchmark` | **第二十一次力学④**：分岔点检测与分支切换（`BIFURC=1`）/ `pivotRatio` + 一致切线最小特征值双确认 / 高拱 von Mises 反对称分岔 `L³=L0·h²` 闭式锚点（先于对称极值点）/ 模态扰动切换后承载力降与对称破缺 / 对称模态 / 零幅值 / 越界模态负例 / 二进制逐字节重放；FEM 自洽，不跑 ANSYS，默认零污染 | 高拱 von Mises 桁架（B=1,H=3） | **42** |
| `dynamic_snapthrough_3d/` | `dynamic_snapthrough_3d_benchmark` | **第二十一次力学⑤**：Newmark-β 隐式动力时程 + 一致/集中质量 + Rayleigh 阻尼（`dyn_probe`，独立新模块）/ 独立 SDOF RK4 逐采样点位移/速度锚点 / `P=0.85·P_cr` 低于静力极限仍动力跃越 / 爬升 / 半正弦 / 低荷载 / 阻尼 / 质量 / dt 加密 / 能量外功 / 零质量 / 零步长 / 非法 β / `DYN=0` 负例 + 二进制逐字节重放；FEM 自洽，不跑 ANSYS | 浅拱 von Mises 桁架（B=2,H=0.5） | **88** |
| `prestress_loss_anti_2d/` | `prestress_loss_anti_2d_benchmark` | B4 σl2 附录 G 反摩擦 / 分项损失明细 | **117** |
| `prestress_loss_creep_2d/` | `prestress_loss_creep_2d_benchmark` | B4 σl6 附录 C 显式表值 / 分项损失 | **142** |
| `creep_shrinkage_time_2d/` | `creep_shrinkage_time_2d_benchmark` | 结构时变徐变链 | **75** |
| `stage_loss_2d/` | `stage_loss_2d_benchmark` | 2D 阶段分项损失 + 阶段有效预加力 | **269** |
| `unstressed_curvature_3d/` | `unstressed_curvature_3d_benchmark` | B5 成桥态无应力曲率 | **111** |
| `dual_plane_suspension_3d/` | `dual_plane_suspension_3d_benchmark` | 双主缆 1000 m 地锚式 / 多平面镜像 | 见目录说明 |
| `combo_system_3d/` | `combo_system_3d_benchmark` | 协作体系内核 opt-in（`SYSTEM=COOP`） | 见 CHANGELOG |
| `stage_ce_jack_3d/` | `stage_ce_jack_3d_benchmark` | 分级顶推 stage CE 注入 | 见目录 `.dat` |
| `combo_3d_builder/` | `combo_3d_builder_benchmark` | 斜拉-悬索协作建造器（第 5 求解键） | 见 CHANGELOG |
| `beam_arch/` | `beam_arch_benchmark` | 梁拱/拱梁线性共同受力建造器 | 见 CHANGELOG |
| `timoshenko_3d/` | `timoshenko_3d_benchmark` | B3 3D 剪切变形梁（`SHEAR3D` opt-in） | 28/28 |
| `creep_kappa_3d/` | `creep_kappa_3d_benchmark` | B2c dφ-κ0 龄期松弛耦合（`K0COUPLE` opt-in，两步闭式） | 36/36 |

另有 4 个解析/内核单测（`analytical_exact_solutions_2d/3d`、
`nonlinear_co_rotational_3d`、`shape_sensitivity_3d`）与 1 个
`dat_byte_regression`。**当前口径为 48 个 CTest**：
② 阶段 23 项 → ③a 25 项 → ③b 26 项 → Riks 闭环 27 项 → 五项力学 32 项 →
B4/B5 与徐变链 37 项 → 双索面 38 项 → 3D CE 39 项 → 协作体系 40 项 →
分级顶推 CE / 组合体系 benchmark / 建造器 / 梁拱组合至 44 项 →
阶段 2A σl2 3D 中间量 benchmark 至 45 项 →
B1-B 内核级协作找形（COOP_FIND opt-in）至 46 项 →
B3 3D Timoshenko 剪切变形梁（SHEAR3D opt-in）至 47 项 →
B2c dφ-κ0 龄期松弛耦合（K0COUPLE opt-in，两步解析解）至 48 项。
历史累加记录（保留作锚点）：③a 实测 `ctest` 25/25；③b 26/26；Riks 闭环后
27/27；位移控制 28/28；初始缺陷 29/29；材料非线性 30/30；分支切换 31/31；
动力 snap-through 32/32。**当前实测** `ctest --test-dir build -N` 为
`Total Tests: 48`，`build/` 下有 50 个 exe；`ctest -L benchmark` 为 43 项。

> **构建工具链必须与冻结证据一致**：历史冻结输出全部由
> `C:/msys64/mingw64/bin/g++.exe`（`-O3 -DNDEBUG`）产出。若改用
> `C:/msys64/ucrt64/bin/c++.exe`，牛顿残差 / 模态向量的末位浮点会漂移，
> 逐字节守卫会红（不是力学回归）。干净 configure 请显式指定编译器：
> `cmake -S . -B _d_build -G Ninja -DCMAKE_BUILD_TYPE=Release
> -DCMAKE_CXX_COMPILER=C:/msys64/mingw64/bin/g++.exe`。
> 第 24 项冻结证据已用该规范工具链重新生成、保持严格逐字节重放；
> 第 25 项的 FEM 证据与 BS 侧算例目录共享，改用
> `tests/benchmark/replay_tolerance.py` 的结构化跨工具链比较
> （`λ/CTRL/DS/PIVOT` 相对 `<1e-9`、`RES` 绝对 `<0.1 N`，其余行逐位一致）。

各目录的 `README.md` 记录该阶段的建模口径、ANSYS APDL 语义、容差来源与
已知边界；`nonlinear_ansys_3d/probes/` 归档 A~G 阶段全部 16 个 ANSYS 语义
探测脚本，`beam_nl_ansys_3d/probes/`、`snap_through_ansys_3d/probes/`
与 `frame_postbuckling_3d/probes/` 归档 J/K/L/N 阶段物理诊断脚本，
`completion_stability_3d/probes/` 归档第十九次 ① 的冻结 cases 生成器
与 ② 阶段的四个 ANSYS 两段求解物理诊断探针
（只入库 `.py` / `.md`，不进 CTest）。

## 从零复现（换机 / 重建）

`build/` 及其 `CTestTestfile.cmake` 由 CMake 生成、被 `.gitignore` 排除，
**不入库**。干净的 configure 会自动生成全部 44 条注册，不需要手工同步。

```bash
# MSYS2 / MinGW-w64 环境。**必须显式锁定 mingw64 编译器**（见上方工具链说明），
# 否则 CMake 可能挑到 ucrt64 的 c++.exe，逐字节守卫会红。
export PATH="/c/msys64/usr/bin:/c/msys64/mingw64/bin:$PATH"

# 方案 A：Ninja（推荐，路径处理最稳）——③a 全量回归实测用 _d_build
cmake -G Ninja \
  -DCMAKE_MAKE_PROGRAM="C:/msys64/mingw64/bin/ninja.exe" \
  -DCMAKE_CXX_COMPILER="C:/msys64/mingw64/bin/g++.exe" \
  -DCMAKE_BUILD_TYPE=Release \
  -DPython3_EXECUTABLE="C:/Users/user/anaconda3/python.exe" \
  -S D:/AI-work/FEM-Eigen -B D:/AI-work/FEM-Eigen/_d_build
cmake --build D:/AI-work/FEM-Eigen/_d_build -j2
ctest --test-dir D:/AI-work/FEM-Eigen/_d_build --output-on-failure

# 方案 B：MSYS Makefiles
cmake -G "MSYS Makefiles" \
  -DCMAKE_MAKE_PROGRAM="C:/msys64/usr/bin/make.exe" \
  -DCMAKE_CXX_COMPILER="C:/msys64/mingw64/bin/g++.exe" \
  -DCMAKE_BUILD_TYPE=Release \
  -DPython3_EXECUTABLE="C:/Users/user/anaconda3/python.exe" \
  -S D:/AI-work/FEM-Eigen -B D:/AI-work/FEM-Eigen/build_msys
```

**实测（2026-11-15 / 11-16，本机 MSYS2 / GCC 16.2 / mingw64）**：方案 A 干净
configure 在 ③a 阶段自动生成 **25 条 `add_test`**、③b 后为
**26 条**、Riks 闭环后为 **27 条**，`cmake --build -j2` 编译产出
**全部 40 个 exe**（K 阶段 `beam_nl_probe`、L 阶段 `snap_probe`、N 阶段
`frame_probe` 之后，第十九次 ① / ② / ③a 与第二十次 ③b 都只改
`cable_solver.exe` / 头文件 / 冻结证据、不新增 exe）。③a 全新目录
`ctest` **25/25 Passed**，③b 注册第 26 项后 `ctest` **26/26 Passed**，
Riks 闭环注册第 27 项后 `ctest` **27/27 Passed**。

**当前（HEAD=`ff4e51c`）**：CTest 注册 44 条、`build/` 下 49 个 exe，`ctest --test-dir build -N` 实测 `Total Tests: 44`；构建统一走仓库根的构建配置脚本（Ninja + mingw64 g++），历史 `_d_build` 目录已清理。
即换机后无需手工同步
`CTestTestfile.cmake`，也无需 ANSYS 许可即可全量回归；M 阶段主链路
口径与数字见 `stable_path_3d/README.md`，N 阶段 CR 梁刚接框架
后屈曲口径见 `frame_postbuckling_3d/README.md`，第十九次 ①
成桥态起点口径见 `completion_stability_3d/README.md`，第十九次 ②
真实斜拉桥两段对标口径见 `completion_bridge_3d/README.md`，③a 的
同源修复与极值点 / 下降段口径见 `completion_basis_3d/README.md`、
`bridge_limit_point_3d/README.md`，③b 的施工阶段中间态起点口径见
`stage_stability_3d/README.md`。
全量重编译在本机
约需 10 分钟（头文件 `fem_3d_nl.hpp` 较大）；内存有限时建议 `-j 2`，
实测 `-j 8` 与其它任务并发会触发 `cc1plus.exe: out of memory`，与代码无关。

> **跨机环境坑（2026-11-17 已根治）**：旧 `build/` 缓存的生成器是
> `MinGW Makefiles`，`CMAKE_MAKE_PROGRAM` 配成 MSYS 的 `/usr/bin/make.exe`
> （试编译阶段路径被反斜杠截断、报乱码），且 Makefile 写死旧机的
> `C:\Program Files\CMake\bin\cmake.exe`——换机后路径失效、
> `cmake --build build` 卡在 `cmake_check_build_system`。根因是 `build/`
> 是**机器本地产物、不入库、不可跨机携带**。现 `build/` 已重建为 Ninja，
> 换机后跑仓库根的 `configure_build.ps1` 即可一键探测工具链、自动清理失效
> 缓存并重建（锁定 mingw64 g++，不写死安装路径）。不要对该缓存直接重配。

```powershell
# 全量回归（PowerShell，输出 ASCII）。-BuildDir 需指向与冻结证据同工具链的构建目录，
# 默认 build；干净 Ninja 构建用 _d_build。
powershell -ExecutionPolicy Bypass -File D:\AI-work\FEM-Eigen\run_tests.ps1 -BuildDir _d_build
```

## 新增一个 benchmark 的检查清单

1. `cases/` 放归档 `.dat` / `.inp` / `.out` / CSV / 报告；`.csv` 需被
   `.gitignore` 的 `!tests/benchmark/*/cases/*.csv` 放行。
2. `reference/*.json` 由 `build_reference*.py` 从冻结 CSV 生成，派生量
   要在 JSON 里写清 `derived` 口径并由脚本重算校验，防黄金值漂移。
3. `compare_*.py` 提供 `--bin/--cases/--reference`，离线为默认，
   `--live-ansys` 可选；退出码 0 才算 PASS。
4. `CMakeLists.txt` 里 `add_test(NAME ...)` + `set_tests_properties(...
   TIMEOUT 900 LABELS "benchmark")`，并在 `run_tests.ps1` 末尾追加一段。
5. 本文件与对应目录 `README.md` 同步更新；跑一次 `ctest` 与
   `run_tests.ps1 -BuildDir <dir>` 确认全绿；若新增冻结输出，须用与历史
   证据相同的 mingw64 工具链生成（见上方「构建工具链」说明）。
