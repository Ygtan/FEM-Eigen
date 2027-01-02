# FEM-Eigen 使用说明书

## 1. 概述

FEM-Eigen 是一个轻量、无第三方运行依赖的 C++ 有限元程序，面向桥梁结构静力分析，包含两套内核：

- **二维内核**（`fem.hpp` + `fem_2d.cpp`）：平面杆系结构（梁、桁架、索、压杆、刚臂），覆盖施工阶段、影响线、车道荷载、预应力、徐变收缩、温度、几何非线性。
- **三维内核**（`fem_3d.hpp`）：空间梁格结构（桁架、梁、薄壁梁），覆盖施工阶段包络、影响线/影响面、多车道荷载、模态/屈曲。

### 单位约定

| 物理量 | 单位 |
|---|---|
| 长度 | m |
| 力 | N |
| 应力 / 弹性模量 | Pa |
| 密度 | kg/m³ |
| 线质量（附加质量） | kg/m |
| 面积 | m² |
| 惯性矩 | m⁴ |
| 翘曲常数（扇形惯性矩）`IW` | m⁶ |
| 转角 / 翘曲率 | rad / rad/m |

输入文件、输出文件、命令行均使用上述单位，**程序不做单位换算**。

## 2. 快速开始

### 2.1 编译

环境要求：MSYS2 的 **mingw64** 工具链（编译器与 SuiteSparse/CHOLMOD 必须同属 mingw64，混用 ucrt64 会导致运行库不一致）。CMake 4.x 为独立安装。

**换机 / 干净 checkout 后先跑一键配置**（自动探测工具链、锁定 Ninja + mingw64 g++，不写死安装路径；会清理跨机带来的失效 `build/` 缓存）：

```powershell
powershell -ExecutionPolicy Bypass -File configure_build.ps1
```

手工等价命令（不要把生成器换成 MinGW Makefiles：本机 mingw64 无 `mingw32-make`，CMake 会退回 MSYS make 导致路径转义失败）：

```powershell
$env:PATH = "C:\msys64\mingw64\bin;C:\msys64\usr\bin;$env:PATH"
cmake -S . -B build -G Ninja `
  -DCMAKE_MAKE_PROGRAM=C:/msys64/mingw64/bin/ninja.exe `
  -DCMAKE_CXX_COMPILER=C:/msys64/mingw64/bin/g++.exe `
  -DCMAKE_BUILD_TYPE=Release -DFEM_USE_CHOLMOD=ON
cmake --build build -j8
```

### 2.2 运行

二维模型（`*NODE` 两坐标）：

```powershell
.\build\example_mixed.exe model.dat
```

三维模型（`*NODE` 三坐标）：

```powershell
.\build\example_3d_beam.exe model.dat      # 单个静力工况
.\build\example_3d_grillage.exe bridge.dat # 梁格 + 施工阶段包络
```

`example_3d_grillage` 对没有 `*STAGE` 的非阶段静力模型会自动调用 `solveModel3D()`，
并把结果包装为 `STAGE1` 单阶段摘要：顶层 `*CLOAD` / `*ELEMENT_LOAD` / `*GRAVITY` /
`*SELF_WEIGHT` / `*TEMPERATURE` / `*ELEMENT_TEMPERATURE` / `*TEMP_PROFILE` 均进入
成桥位移、六分量杆端力、阶段/梁包络与活载输出，不再静默输出全零。含 `*STAGE` 的模型
仍只接受阶段荷载段，混用顶层分布/重力/自重/温度会显式报错；顶层 `*CLOAD` 仅保留
给单阶段一次成桥模型与线性报告器共用的双写通道，不会被阶段求解器重复叠加。

`example_3d_grillage.exe` 的入口已统一捕获 C++ 异常：输入缺失、节点引用错误、
矩阵奇异或阶段校验失败时，会在 stderr 输出 `错误: ...` 并以退出码 1 正常结束，
不会再因未捕获异常触发 Windows `abort()`/程序异常窗口。BridgeStudio 会把该 stderr
显示为求解错误，并在失败作业目录保留 `status=failed` 的 `run_manifest.json`。

### 2.3 回归测试

```powershell
.\run_tests.ps1      # 全部测试（解析解 + 逐字节回归 + ANSYS 对标）
ctest --test-dir build  # 等价入口
```

`dat_byte_regression` 把 37 个 `verify_*.dat` 算例的输出与
`tests/regression/baselines/` 下的黄金基线逐字节比对。**任何改动
`example_*.cpp` 输出行、`defaultEnvelopeSpecs` 规格、
`envelope3DFromInfluence` 的乘子或积分权重的提交，都必须同步刷新基线**：

```powershell
python tests/regression/compare_regression.py --freeze --bin build --src . --baseline tests/regression/baselines
```

刷新前先跑一次不带 `--freeze` 的比对，确认差异全部能解释；刷新时**只提交
真正有内容变化的文件**——`--freeze` 会把 37 个文件全量 `copy2`，CRLF/LF
行尾差异会把无变化文件也标成 `M`。每条基线变动都要在 `CHANGELOG.md` 写明
数值依据。2026-11-09 曾因 `6a2d439`（二维包络新增位移行）与 `09c56bc`
（补线荷载梯形积分权重）两处有意变更后未同步基线，导致该项长期 3/37
失败；已刷新并恢复 6/6 全绿，详见 CHANGELOG 当日条目。

**③a（第十九次）之后的回归口径**：`tests/benchmark/` 下已合计
**25 个 CTest**，全部由 `run_tests.ps1` 与 `ctest` 双入口覆盖。新增的第 24 项
`completion_basis_3d_benchmark`（起点同源 + 施工阶段共存，110 项检查）与
第 25 项 `bridge_limit_point_3d_benchmark`（真实桥梁越过极值点，140 项检查）
都是**纯离线**回归：只读冻结证据与黄金值，必要时用当前二进制重放，
不重跑 ANSYS。**③b（第二十次）新增第 26 项**
`stage_stability_3d_benchmark`（施工阶段中间态起点全过程稳定，
214 项检查）；同次 Riks 闭环再新增第 27 项
`riks_stage_stability_3d_benchmark`（STAGE 起点的 Wempner–Riks
正交轨迹，闭式 + 双方法交叉，63 项守卫）后合计 **27 个 CTest**，
同样是纯离线回归。

**第二十一次五项力学 / 第二十三~二十四次 B4 之后的回归口径**：新增力学①~⑤
（位移控制+线搜索、初始缺陷+敏感性、材料非线性本构、分岔切换、动力
snap-through）五项 opt-in benchmark，以及 B4 的 σl2 附录 G 反摩擦
（第 33 项 `prestress_loss_anti_2d_benchmark`，117 checks）、σl6 附录 C
显式表值（第 34 项 `prestress_loss_creep_2d_benchmark`，142 checks）、
结构时变徐变链（第 35 项 `creep_shrinkage_time_2d_benchmark`，75 checks）、
2D 阶段分项损失 + 阶段有效预加力（第 36 项 `stage_loss_2d_benchmark`，269 checks）与
B5 成桥态无应力曲率（第 37 项 `unstressed_curvature_3d_benchmark`，111 checks）。
合计 **37 个 CTest**（截至第二十四次的历史口径），全部离线，由 `run_tests.ps1` 与 `ctest` 双入口覆盖。

**当前状态（HEAD=`ff4e51c`）**：CTest 已注册 **44 项**，第 40~44 项依次为组合体系内核 opt-in、分级顶推 stage CE 注入、组合体系 benchmark、组合体系建造器与梁拱组合 benchmark；`ctest --test-dir build -N` 实测 `Total Tests: 44`。
其中第 35 项用只读探针 `creep_probe_2d.exe` 暴露 `code_loads.hpp` 连续拟合
的 `φ0/βH/εcs0` 与逐龄期 `φ/εcs/βs/E_eff`，由独立 Python 闭式 oracle
逐键核对，并以硬断言锁死与 σl6 表值链的口径隔离（βH 803.25 vs 961.76、
εcs0 3.674e-4 vs 0.310e-3）；口径与公式见 `input_format.md` §徐变模型
与该 benchmark 的 `README.md`。σl2/σl6 均为 opt-in 默认全关，冻结证据
逐位零污染。

第 36 项用 `example_stage.exe --stage-loss-detail` 把 2D 阶段 LOSSREF 束的
分项损失写到独立 `<stem>.stage.loss.txt`（`BASIS=2d_stage` /
`STAGE<n> P<id>`，字段顺序与 3D `stage prestress loss` 一致），与非阶段
`<stem>.loss.txt`（`BASIS=2d_global`）严格隔离；独立 Python 闭式 oracle
逐键核对 σl1~σl6 / σpe / RATIO 及附录 G / 附录 C 中间量，含硬/软负例、
默认逐位零污染、2D/3D 同参同值与 FE/BS 源码契约守卫。第二十七次在同一
第 36 项内加 `--stage-prestress-force`（`[PRESTRESSFORCE2D]` /
`BASIS=2d_stage` / `STAGE<n> P<id> SIGMA_CON= P= LOSS= PE=`，写独立
`<stem>.stage.force.txt`），补 2D 缺的「阶段有效预加力」输出段；`PE` 与
`processPrestress` 里那一次 `Pe = ps.P * loss` 同源、不重算，2D 的 `PE=`
即 3D `stage prestress force` 段的 `Pe=`。checks 由 167 增至 **269**。
2D 侧能力矩阵该格随之由 `2D=P` 推 `2D=Y`，`Y` 的口径是**平面内完整**
（六项公式同源 + 非阶段/阶段明细段 + 阶段维度 + 阶段有效预加力），
**不含三向空间量**；真实制造参数与分项损失 ANSYS 对拍 2D/3D 同样没有。

第 37 项（B5 第二十六次）在 3D 线性梁增 opt-in 无应力曲率：`*EN` 单元行
`K0Y=` / `K0Z=`（1/m，默认 0）→ `elementEquivalentLoad3D()` 追加固端力
`f_eq(θ₁)=−EI·κ0`、`f_eq(θ₂)=+EI·κ0`，因该函数同时供组装 `F0` 与端内力
恢复，故 `K·u = f_ext + f_eq`、端内力自动为 `M = EI(κ − κ0)`；`κ0=0` 时
逐位不变。`example_3d_report.exe --curvature-detail` 写独立
`<stem>.curvature.txt`（`[UNSTRESSED_CURVATURE]`），默认不写。基准锚点是
悬臂 `v₂=κ0L²/2` / `θz₂=κ0L` 且端内力恒零、两端固结 `Mz=−EIzκ0`、简支
加集中力时**内力与 κ0 无关**而位移叠加 `κ0L²/8`。**B5 仍只是 FEM 自洽
口径**：不接真实制造参数、不做 ANSYS 对拍、未覆盖共转列式 `CRElemData`；
不得把「节点预抬高」写成「无应力曲率已实现」。

指定干净构建目录用 `-BuildDir` 参数：

```powershell
.\run_tests.ps1 -BuildDir _d_build
ctest --test-dir _d_build --output-on-failure -j2
```

**构建工具链必须与冻结证据一致**：历史黄金值由
`C:/msys64/mingw64/bin/g++.exe` 产出，混用 `ucrt64/bin/c++.exe` 会让
`[STABILITY]` 的 `RES` / `PIVOT` 末位、`[MODAL]` 振型向量出现
CRT / libm 级浮点漂移，逐字节重放会误报。干净 Ninja 构建请显式指定编译器：

```powershell
cmake -S . -B _d_build -G Ninja -DCMAKE_BUILD_TYPE=Release `
  -DCMAKE_CXX_COMPILER="C:/msys64/mingw64/bin/g++.exe" `
  -DPython3_EXECUTABLE="C:/Users/user/anaconda3/python.exe"
cmake --build _d_build -j2
```

第 25 项与 BridgeStudio 算例目录共享 FEM 证据，其跨工具链重放由
`tests/benchmark/replay_tolerance.py` 结构化比较（`LAMBDA/CTRL/DS/PIVOT`
相对 `<1e-9`、`RES` 绝对 `<0.1 N`，非逐点行与 `STEP/ITER/CONVERGED`
仍逐位一致）；冻结文件本身的 `sha256` 与黄金值自洽判据**不放宽**。
`_c_build/` / `_d_build/` 已在 `.gitignore` 中排除，不入库。

## 3. 两套输入格式

程序根据节点坐标维度自动区分二维/三维模型，二者关键字风格一致但有差异：

| 项目 | 二维 | 三维 |
|---|---|---|
| 节点 | `*NODE 1 x y` | `*NODE 1 x y z` |
| 单元类型 | `*ET`：`BEAM`/`TRUSS`/`CABLE`/`STRUT`/`RIGID`/`RIGID_PIN` | `*ET`：`TRUSS`/`BEAM`/`BEAM7` |
| 材料 | `*MP`（`E`/`ALPX`/`DENS`） | `*MP`（`E`/`DENS`） |
| 实常数 | `*R`（`A`/`I`/`WT`/`WB`/`H` 等） | `*R`（`A`/`IY`/`IZ`/`J`/`G`/`WT`/`WB`/`WY`/`WTORS`/`IW`/`ADDMASS` 等） |
| 自由度 | 每节点 3 个：u、v、θ | 每节点 6 个：u、v、w、θx、θy、θz（`BEAM7` 为 7 个，多一个翘曲率 φ） |
| 索长 / 目标索力 opt-in 段 | `*CABLE_LENGTH2D` → `[LENGTH2D]`（2D 平面索长闭合，无垂度线性杆）；`*CABLE_OPT2D` → `[OPT2D]`（平面索力优化，MINMAXM + 显式索力箱，仍不等于 3D `[OPT]`） | `*CABLE_BRIDGE` 的 `OPTIMIZE=` / `MODE=TENSION` 或 `MODE=COMPLETION` → `[OPT]` / `[LENGTH]` |

预处理宏（二维）：`*FILL a b`（等分生成节点）、`*DO … *ENDDO`（循环）。

完整语法见 `input_format.md`（二维）与 `input_format_3d.md`（三维），本节只讲“怎么选”与新增功能。

## 4. 单元类型怎么选

| 需求 | 选择 | 说明 |
|---|---|---|
| 常规梁 / 刚架 | `BEAM` | 默认，二维 3 自由度、三维 6 自由度 |
| 薄壁开口截面（工字梁、槽钢）受约束扭转 | `BEAM7`（三维） | 7 自由度，需在 `*R` 给 `IW` |
| 只受拉构件（吊杆、斜拉索） | `CABLE` | 受压自动退出 |
| 只受压构件（压杆） | `STRUT` | 受拉自动退出 |
| 可拉可压杆件 | `TRUSS` | 双向 |
| 刚体连接 | `RIGID` / `RIGID_PIN` | `RIGID_PIN` 不传弯矩 |

`CABLE`/`STRUT` 的初应变 `ISTRN`：`CABLE` 配 `ISTRN>0` 表示预张紧；`STRUT` 配 `ISTRN<0` 表示预压缩。

## 5. 分析类型怎么选

`*ANALYSIS TYPE=LINEAR`（默认）或 `*ANALYSIS TYPE=NONLINEAR TOL=1e-6 MAXITER=50`。

- `LINEAR`（方案 A）：线弹性 + `CABLE`/`STRUT` 单向开关迭代。绝大多数常规结构用它。
- `NONLINEAR`（方案 C）：Newton-Raphson 几何非线性（覆盖 `TRUSS`/`CABLE`/`STRUT`），适合大位移、索的几何刚度效应、非线性施工阶段；`BEAM` 用线性欧拉梁切线 + 一阶 P-Δ 几何刚度，**端部释放（`*RELEASE`）同样生效**（局部切线凝聚后装配，见 `input_format.md` §7.14）。

判断依据：位移很小、索始终张紧时两者结果几乎一致，用 `LINEAR` 更快；存在大位移或索可能松弛时用 `NONLINEAR`。

## 6. 求解器怎么选（二维 `example_mixed`）

命令行：`--solver 名称`。可用值：`LDLT`（默认）、`LLT`、`LU`、`QR`、`CG`、`BICGSTAB`、`AMGCL`、`CHOLMOD`。

| 情形 | 建议 |
|---|---|
| 常规对称正定（默认） | `LDLT` |
| 需要纯 Cholesky | `LLT` |
| 切线矩阵非正定 / 病态（几何非线性） | `LU` 或 `BICGSTAB` |
| 最小二乘 / 欠定 | `QR` |
| 超大规模稀疏（高性能） | `CHOLMOD`（需 SuiteSparse）或 `AMGCL`（需 AMGCL 头文件） |

求解器对比：`example_mixed.exe --compare model.dat`。

三维内核内部使用 `SimplicialLDLT`（失败自动回退 `SparseLU`），暂不通过命令行切换。

## 7. 预应力方法怎么选

`*PRESTRESS` 的 `METHOD`：`AUTO`（默认）/`EQUIV`/`TENDON`。

- `AUTO`：`LINEAR` 分析自动用 `EQUIV`，`NONLINEAR` 分析自动用 `TENDON`，推荐。
- `EQUIV`：把有效预应力换算成等效荷载（横向均布 + 端部弯矩 + 轴力），只对 `BEAM`。梁组只有一端 `dof1` 自由时在该端施加 `Pe`；两端都自由时施加自平衡力对 `+Pe/-Pe`（连续梁中间跨逐跨张拉走这条）；两端都固定时报错，改用 `TENDON`。不做筋-混凝土协同，也不含分项损失。
- `TENDON`：自动生成 `CABLE` 筋单元 + `RIGID_PIN` 刚臂，保留真实筋几何，适合非线性。

损失用 `LOSS` 系数一次性折减；若需按规范逐项计算（锚固、摩擦、弹性压缩、松弛、收缩徐变），用 `prestress_loss.hpp` 的 `computePrestressLosses`（见 §9.7）。

## 8. 约束与荷载

### 8.1 支座约束 `*BOUNDARY`

刚性约束：`<节点|区间> <dof|区间> <值>`。值非零表示支座沉降/强制位移。

**弹性支承（新增）**：第四列 `K=<刚度>`，该自由度变为接地弹簧。

```text
*BOUNDARY
1 1-3 0.0
10 2 0.0 K=2.0e6   ! 节点10 的 v 由竖向弹簧支承
```

三维同样支持：`<节点> <dof 或 a-b> [值] [K=刚度]`。

### 8.2 常见荷载

| 关键字 | 含义 |
|---|---|
| `*CLOAD` | 节点集中力 / 力矩 |
| `*ELEMENT_LOAD` | 单元分布荷载（二维 `GY` 等方向；梁上梯形/均布） |
| `*TEMPERATURE` / `*ELEMENT_TEMPERATURE` | 均匀温度 / 单元温度 |
| `*TEMP_PROFILE` | 规范竖向温度梯度 |
| `*GRAVITY` | 重力加速度（配合 `DENS` 自动自重） |
| `*SELF_WEIGHT` | 显式自重（旧格式兼容） |
| `*CE` | 约束方程（主从自由度关系） |
| `*CREEP` / `*SHRINKAGE` | 徐变 / 收缩（AEMM） |
| `*RELEASE` | 梁端释放：2D 支持 `N/V/M`；3D `BEAM` 支持 `N/VY/VZ/T/MY/MZ`（线性静力/线性阶段静力凝聚；模态/屈曲用同一释放变换 `CᵀFC` 凝聚刚度、Guyan 一致质量与几何刚度；`BEAM7`/非线性/稳定路径仍不支持） |

三维 `*RELEASE` 行格式为 `<单元号/区间/逗号列表> I|J <分量...>`（如 `1 J MY`、
`2 I MY`）；端部也可写 `1/2`，分量兼容 `FX/FY/FZ/MX`。释放后的刚度、分布
荷载/自重、温度与无应力曲率一致节点荷载及收缩初应变均按静力凝聚装配，释放端
杆端力强制为 0。释放形成内铰导致节点转动零刚度且无节点弯矩时自动补零约束；
若该自由度仍承受节点弯矩则显式报错。释放模型可使用显式 `IMPACT=1+μ`（≠1.0）
的 `*LANE_3D`，也可留空/写 1.0 由释放后的模态基频自动求冲击；三维释放已
通过释放凝聚支持模态与线性屈曲（一致质量用 Guyan 凝聚，几何刚度同变换），
非线性/稳定路径仍显式拒绝。详见 `input_format_3d.md` 对应小节。

### 8.3 影响线与车道荷载

二维：`*INFLUENCE` 指定响应，`*LANE_LOAD` 给车道 q/p。

三维：

```text
*LANE_3D
NODES=1,2,3 Q=-10.0 P=-100.0 DOF=2 IMPACT=1.15 REDUCTION=0.9

*LANE_SURFACE_3D
X_NODES=1,2,3 Y_NODES=1,2 Q=-10.0 P=-100.0 DOF=2 LANE_COUNT=2 IMPACT=1.15
```

**自动车道荷载（新增）**：`CODE=JTG_D60` 按车道跨径自动生成 `Q=10.5 kN/m`、`P=Pk(L)`（L≤5m→270kN，L≥50m→360kN，中间线性内插），影响面再按 `LANE_COUNT` 自动横向折减。

```text
*LANE_3D
NODES=1,2,3 DOF=2 CODE=JTG_D60
```

冲击系数可先用 `example_modal` / `example_3d_modal` 求基频，再由 JTG D60 公式（`impactCoefficientFromFrequency`）换算后填 `IMPACT`。

## 9. 新增功能专项说明

### 9.1 弹性支承

`*BOUNDARY` 第四列 `K=`（见 §8.1）。`K>0` 时刚度加到对角线上、基准位移产生等效荷载 `K·value`；不再作为刚性约束。适用桥墩弹性支座、桩基弹簧、地基反力等。

### 9.2 七自由度薄壁梁 `BEAM7`（约束扭转/翘曲）

三维专用。每节点 7 个自由度（多一个翘曲率 `φ=dθx/dx`），用于薄壁**开口**截面（工字梁、槽钢）的约束扭转。

```text
*ET
1 BEAM
2 BEAM7
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9
2 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9 IW=1e-10
```

`IW` 为扇形惯性矩（m⁶）。`IW=0` 时退化为圣维南扭转，与 `BEAM` 等价。`example_3d_beam_live` 会为 `BEAM7` 额外输出双力矩 `B` 包络。

### 9.3 变截面

- 二维：`section.hpp` 的 `VariableSection`（控制点 + 线性插值），配合纤维截面/组合梁使用，采用“单元中点截面”近似。
- 三维：`beamElementFromSection` 从 `VariableSection` 取中点截面生成 `BeamElement`；等价做法是给每根梁单元直接赋插值后的 `A/IY/IZ/J`，网格加密即收敛。

### 9.3a 3D Timoshenko 剪切变形梁（B3，opt-in）

默认仍为 Euler-Bernoulli；`.dat` 写 `*SHEAR3D ENABLE=1`（或
`*SHEAR3D=1`）并在 `*R`/`*EN` 给出 `ASY/ASZ` 或 `KY/KZ`（`K` 为双向
简写）才启用。有效剪切面积单位 m²，修正系数无量纲；同一方向 AS 与 K
同时出现、缺项、非正值、非 BEAM 挂剪切字段均显式拒绝。

该开关同时作用于线性装配、杆端力恢复、共转链与 ρA/ρI 质量矩阵；
`example_3d_report --shear3d-detail` 写独立 `.shear3d.txt`。独立闭式
锚点见第 47 项 CTest：悬臂端挠度 `PL³/(3EI)+PL/(κGA)`。
**能力矩阵仍为 P**：本项只证明 opt-in 内核能力，不把全部 3D 高级能力升 Y。

### 9.4 纤维截面与材料非线性

`section.hpp`：把截面离散为纤维（y、z、面积、材料），统一计算面积/惯性矩/形心/上下缘，支持组合截面（各纤维不同 `E`）、温度按纤维积分、材料非线性（`STEEL` 理想弹塑性屈服、`CONCRETE` 受拉开裂）。

### 9.5 自振频率 / 屈曲 / 冲击系数

- 二维：`example_modal.exe model.dat`（`computeNaturalFrequencies2D`、`computeBucklingFactors2D`、`impactCoefficientFromFrequency`）。
- 二维模态明细（**opt-in，默认关闭**）：`example_modal.exe model.dat --modal-detail` 在 `<stem>.modal.txt` 末尾追加 `[MODAL2D]` 段，给出各阶周期 `T=1/f`、X/Y 两向有效参与质量 `Γ_d²/(φᵀMφ)`、各节点三自由度振型分量。实现见 `modal_output_2d.hpp`，与 3D `modal_output_3d.hpp` 同构、不求解新特征值。方向口径为 `BASIS=xy`：2D 每节点 3 dof（1=u 水平、2=v 竖向、3=θz 转角），**没有出平面自由度，故不设 Z 向参与质量（不是 0）**；θz 只作振型展示、不设参与质量。不加开关时 `.modal.txt` 与控制台输出逐字节不变，回归黄金基线无需刷新；`NMODES=0`、振型缺失或维度不符写 `ERROR=`，不摆空表、不补零。
- 三维：`example_3d_modal.exe model.dat`（`computeNaturalFrequencies3D`、`computeBucklingFactors3D`）。质量矩阵需在 `*MP` 给 `DENS`（或 `*R` 给 `ADDMASS`）。
- 自振频率默认走稀疏 shift-invert 特征求解、屈曲走稀疏 Lanczos（`A=L⁻¹KgL⁻ᵀ` 的最大 |μ|，μ<0 对应屈曲模态，λ=-1/μ），均基于 `external/spectra/` 头文件库，大模型从稠密的 O(n³) 降为近似 O(n·k)，几千自由度可秒级完成；若稀疏求解未收敛或分解失败会自动回退稠密求解，结果一致。

### 9.6 规范荷载库

`code_loads.hpp`（JTG D60-2015）：`jtgD60LaneLoadQk()`（10.5 kN/m）、`jtgD60LaneLoadPk(L)`（270~360 kN）、`jtgD60PedestrianLoad()`（3.0 kN/m²）、`jtgD60LaneReduction(n)`（1/1/0.78/0.67/0.60/0.55/0.52/0.50）。输入侧通过 `CODE=JTG_D60` 直接调用（§8.3）。

### 9.7 预应力损失分项

`prestress_loss.hpp` 的 `computePrestressLosses`（JTG 3362-2018 第 6.2 条）分项输出：σl1 摩擦（6.2.2）、σl2 锚具变形/回缩/接缝压缩（6.2.3）、σl3 温差（6.2.4）、σl4 弹性压缩（6.2.5）、σl5 松弛（6.2.6）、σl6 收缩徐变（6.2.7），以及有效预应力 σpe。

- σl5 分两类：钢丝/钢绞线按 6.2.6-1（Ψ·ζ·(0.52σpe/fpk−0.26)σpe）；预应力螺纹钢筋按 6.2.6-2/3（一次张拉 0.05σcon、超张拉 0.035σcon），用 `*PRESTRESS_LOSS` 的 `REBAR=1` 选择。
- 后张法 σpe=σcon−σl1−σl2−σl4，先张法 σpe=σcon−σl2，用 `POST=0/1` 选择。
- 已对照正式条文核对 σl1~σl6 系数。σl2 默认按直线筋 ΣΔl/l·Ep；opt-in `L2ANTI=1` 按附录 G 考虑曲线筋反摩擦，代表值取张拉端 x=0（保守；`L2REPX≠0` 显式拒绝，`ΣΔl≤0` 同样拒绝），明细段在有反摩擦时追加 `LF=` / `DSL2D=` / `DSL2PEAK=` / `BRANCH=`，不输出 σl2(x) 沿程分布；BridgeStudio 可用同批中间量 + 模型束长 L 另出 opt-in 设计辅助表（只读、不接回求解）。两支闭式：`lf≤l` 用 Δσ=2Δσd·lf，`lf>l` 用 Δσ′=Δσd(lf²/l+l)；无摩擦时退化为直线式（BRANCH=0）。σl6 默认由 `ECS`/`PHI` 用户直给，程序不自动算收缩/徐变随龄期发展；opt-in `C2D=1` 用附录 C 显式表值龄期口径：用户按表 C.1.2 / C.2.2 核对录入 `EPS0`/`PHI0`（C50 以上 32.4/fck 折减由用户承担），并给 `C_RH`/`C_H`/`C_T0`/`C_TS`/`C_T`，程序只按解析发展公式组装 εcs(t,t0)/φ(t,t0)（βs/βH/βc，RH 按 C.2.3 取区间代表值 55/80），绝不调用 `code_loads.hpp` 拟合值兜底；缺任一表值显式报错。`C_SKIP=1` 显式声明 σl6 不参与（`C_SOURCE=2`），与缺值报错严格区分。启用时明细段追加 `C_SOURCE=`/`ECS_DEV=`/`PHI_DEV=`/`BETAS=`/`BETAS0=`/`BETAC=`/`BETAH=`/`RHREP=`。
- **2D / 3D 同源**：`parsePrestressLossLine()` 是两边共用的唯一键名映射，`computePrestressLosses()` 是唯一公式。2D 用 `*PRESTRESS ... LOSSREF=<编号>` 引用；3D 用 `*STAGE ... PRESTRESS=<elems>:P=...:E=...:LOSSREF=<编号>` 引用（只在关键字模式可用，与 `LOSS=` 互斥）。3D 侧 `resolvePrestressLosses3D()` 在整份文件读完后把 `σpe/σcon` 写回 `loss`，所以表写在 `*STAGE` 前后都行；没解析过就直接求解会报错，不静默用 1.0。格式与边界见 `input_format_3d.md`「阶段预应力分项损失」。
- **2D 阶段束逐节点偏心 PROFILE（opt-in）**：`*STAGE_PRESTRESS` 支持 `PROFILE=e0,e1,...`（m，向下为正，与 `E1/E2/F` 互斥，点数=单元数+1）。相邻节点间的直线筋段施加端点力与节点力矩，常量 PROFILE 退化为旧 `E1=E2`，多点折线可用于自定义曲线；状态按阶段增量累计，`STAGEEVOL=1` 的 `ΔPe` 与 `PRESTRESS_OFF/ON` 生命周期均沿用同一组 PROFILE 荷载（放张施加精确相反荷载、重新激活恢复当前有效力）。链两端 `dof1` 均固定仍显式拒绝；默认不写 PROFILE 时旧路径逐位不变。格式见 `input_format.md`「阶段预应力」。
- **3D 阶段束逐节点偏心 PROFILE（opt-in）**：`*STAGE ... PRESTRESS=<elems>:P=...:PROFILE=e0,e1,...[:LOSS=...|:LOSSREF=...]` 用逐节点竖向偏心（m，形心上方为正）定义分段折线束，`PROFILE` 与 `E/S` 互斥、点数必须为单元数 + 1。`ELEM` 必须在一条连续开链上按链序列出：多单元链从首列出单元的自由端开始，单单元链按 `EN` 的 `n1→n2` 读取；每个相邻节点间的筋段按直线处理，施加端点力 `±Pe·u` 与关于梁节点的力矩 `r×±Pe·u`，中间节点累加相邻两段。三维线性 `solveModel3DStages()` 与非线性正装 `solveModel3DStagesNonlinear()` 共用 `prestressProfileEquivalentLoads3D()`，生命周期放张/重新激活与 `STAGEEVOL=1` 增量沿用该组荷载；常量 PROFILE 在直梁链上退化为旧 `E=`，旧 `E/S` 路径逐位不变。该口径支持变高梁、梁节点抛物线采样与非共线折线链，但只是节点上的分段线性筋段，不建立独立钢束单元、不表达独立横向偏位，也不自动判定承载力或裂缝；格式与链方向详见 `input_format_3d.md`「阶段预应力」。
- 只有引用了表的束才写 `stage prestress loss` 结果段（σl1~σl6、σpe、RATIO，12 位有效数字）；只给一个总损失比的束不产生这段。σl3/σl5/σl6 属后期损失，不进 σpe，也不进等效荷载的 `Pe = P·(σpe/σcon)`。
- 显式 `FINAL=1`（`PrestressLossInput.finalEffective` / `*PRESTRESS_LOSS FINAL=1`，默认 0）时，`sigmaPe` 改为传力锚固应力再扣 σl3/σl5/σl6 的最终有效应力，`effectivePrestressRatio` 与 `RATIO` 同步使用最终有效比，LOSSREF 的 `Pe=P·RATIO` 自动生效；扣后 σpe≤0 显式报错。`FINAL=0` 的六项明细、SPE、RATIO 与既有 `.dat` 逐位不变；该开关是一次性计入后期损失，不是逐阶段时变损失演化。
- **3D 阶段支座增减（opt-in）**：`*STAGE_BOUNDARY` 写 `<阶段号> NODE=<节点> DOF=<单值或 a-b> [VALUE=<强制位移>]`，`*STAGE_UNBOUNDARY` 写 `<阶段号> NODE=<节点> DOF=<单值或 a-b>`。每个正装阶段都从基础 `*BOUNDARY` 重新开始，本阶段先移除 `UNBOUNDARY` 指向的基础约束，再追加 `BOUNDARY`；新增支座只在本阶段有效，前序阶段新增不会自动继承。线性/非线性 3D 正装均支持，`VALUE` 按该阶段强制位移施加；`finalStageModel3D()`（活载影响线/模态/屈曲基准）沿用最终阶段约束但把约束值归零。解除项必须命中基础约束、新增项不得与未解除基础约束重复、同阶段不可重复；不合法的节点/DOF/引用在解析期报错。3D 线性/非线性倒拆显式拒绝阶段支座变换。
- **3D 阶段卸荷（opt-in）**：`*STAGE_UNLOAD` 写 `<阶段号> NODE=<节点> DOF=<单值或 a-b>` 或 `<阶段号> ELEM=<单元/区间/列表>`（两种写法互斥）；每阶段先按 `(node,dof)` 移除此前各阶段累计的全部 `*STAGE_LOAD`、按 `ELEM=` 移除累计阶段分布荷载，再加入本阶段 `*STAGE_LOAD`/`*STAGE_ELEMENT_LOAD`（同阶段可先卸后加）。节点卸荷只作用于累计阶段节点荷载，不改变预张拉或支座约束；`VALUE` 不适用。线性正装按被卸除累计值的相反数叠加卸载增量，非线性正装在累计 `loadSum` 中同步移除节点卸荷（阶段分布荷载仅线性支持）；`buildStageCumulative3D()` 的阶段荷载快照与 `finalStageBucklingModel3D()` 的屈曲参考荷载均消费卸荷，3D 线性正装与倒拆结果一致。未写该段时默认 `.dat` 与既有数值逐位不变。
- **3D 线性阶段单元分布荷载（opt-in）**：`*STAGE_ELEMENT_LOAD` 写 `<阶段号> ELEM=<单元/区间/列表> DIR=<GX/GY/GZ/LX/LY/LZ> Q1=<N/m> Q2=<N/m>`（`Q1/Q2` 为单元 i/j 端线荷载强度，`BEAM/TRUSS/CABLE` 支持，`BEAM7`/离散单元拒绝）；每阶段按单元增量施加，线性阶段由静态装配转换为一致节点荷载并沿用 `BEAM` 端部释放凝聚。可与 `*STAGE_UNLOAD ELEM=` 搭配实现临时堆载卸载；线性倒拆按阶段累计快照复现，屈曲参考荷载同步累计/扣除。非线性正装与非线性倒拆对阶段分布荷载显式拒绝；顶层 `*ELEMENT_LOAD`/`*GRAVITY`/`*SELF_WEIGHT` 在含阶段模型仍拒绝。未写该段时既有 `.dat`/数值逐位不变。
- **3D 阶段重力/自重（opt-in，线性阶段）**：`*STAGE_GRAVITY` 写 `<阶段号> GX=<gx> GY=<gy> GZ=<gz>`（m/s²，三列必填，自声明阶段起延续；写全零可关闭）；`*STAGE_SELF_WEIGHT` 写 `<阶段号> ELEM=<ALL|单元/区间/列表> RULE=<RHO|MASS> VALUE=<数值>`，为本阶段增量显式自重，`RHO` 乘 `|g|·A`、`MASS` 乘 `|g|`，单元须存在且在本阶段已激活，并须有本阶段或更早阶段的非零重力。自动密度自重 `(DENS·A+ADDMASS)·|g|` 对每个单元只在首次处于有重力阶段计一次，重复写同一重力或分阶段激活新单元不重复计重；显式自重每次声明叠加（可用于二期铺装）。线性正装经一致节点荷载（含 BEAM 端部释放凝聚）求解，`buildStageCumulative3D()` 保存 `gravityLoadsAfter` 使线性倒拆可复现，`finalStageBucklingModel3D()` 屈曲参考荷载同步累计；`StageResult3D` 携带阶段净增量 `elemLoads`/`gravityLoads`，成桥/阶段杆端内力回扣固端力。非线性正装/倒拆与 BEAM7（非零荷载）显式拒绝；顶层 `*GRAVITY`/*SELF_WEIGHT 在含阶段模型仍拒绝。未写两段时既有 .dat/数值逐位不变。
- **3D 阶段均匀/逐单元温度（opt-in，线性阶段）**：`*STAGE_TEMPERATURE` 写 `<阶段号> DT=<dT ℃>`（本阶段均匀温度增量）；`*STAGE_ELEMENT_TEMPERATURE` 写 `<阶段号> ELEM=<单元/区间/列表> KIND=<UNIFORM|GRADIENT> DT=<dT ℃>`（显式 ELEM，不支持 ALL）。与 `*STAGE_TEMP_PROFILE` 同口径，均为本阶段增量施加到当前已激活单元、不跨阶段继承；显式单元须存在、为 BEAM/TRUSS/CABLE 且本阶段已激活，GRADIENT 仅 BEAM 且需梁高 H，BEAM7 均匀升温显式拒绝。线性正装经既有温度等效荷载（含 BEAM 端部释放凝聚）求解，`StageResult3D` 携带 `uniformTemp`/`elemTemps` 使成桥/阶段杆端内力回扣热固端力，非 BEAM 包络同步扣除 `α·ΔT` 热应变（自由 TRUSS 不输出虚假热轴力）；线性倒拆与非线性正装/倒拆对阶段温度显式拒绝。顶层 `*TEMPERATURE`/*ELEMENT_TEMPERATURE 在含阶段模型仍拒绝。未写两段时既有 .dat/数值逐位不变。
- **3D 非阶段静力主链回退（无 `*STAGE` 模型）**：`solveModel3DStages()` 发现模型没有施工阶段时调用静态 `solveModel3D()`，把静态位移包装成 `StageResult3D`（`stage=1`、`staticFallback=true`、全单元 `activeElems`），并保留顶层 `elemLoads` / `selfWeights` / `g` / `gravityLoads` / 温度 / `tempProfiles` 上下文。`compute3DStageEnvelope()`、`compute3DBeamEnvelope()`、`compute3DFinalStageBeamForces()` 在回退分支不按阶段增量清零这些荷载，并按 `activeElems` 跳过未激活单元；`compute3DStageLiveEnvelope()` 返回一次全模型 `STAGE1` 活载位移包络；`compute3DLiveBeamEnvelope()` / `compute3DLiveBeamStateInfluences()` 对无阶段模型也可输出活载梁包络和完整状态影响线。该回退只发生在 `m.stages.empty()`；含阶段模型的顶层 `*ELEMENT_LOAD` / `*GRAVITY` / `*SELF_WEIGHT` / 温度段仍显式拒绝。
- 显式 `STAGEEVOL=1`（`PrestressLossInput.stageEvolve`，默认 0）用于 **2D/3D 施工阶段束**：要求 `FINAL=1`、`C2D=1`、`C_SKIP=0`、全部阶段 `TIME>0` 且不倒退。首次张拉阶段以本阶段 `TIME` 为 `t0`（`t=t0` 时 σl6=0，仍计 σl3/σl5），后续阶段重算附录 C 的 εcs/φ、σl6 与最终有效比，并以 `ΔPe=P·(ratio_new−ratio_old)` 增量等效荷载更新已张拉束；2D 阶段包络与 3D 成桥轴力随之变化。`.stage.force.txt` / `.stage.loss.txt` 仍记录该束张拉阶段的即时计算明细，不把后续包络再写成重复张拉行；逐阶段当前状态由 2D `--stage-prestress-state` 写 `<stem>.stage.state.txt`（`[PRESTRESSSTATE2D]`）、3D summary 写 `stage prestress state`、非线性阶段文件写 `[PRESTRESSSTATE]`，以稳定键 `T<t0阶段> P<id>` 报当前 t0/t/有效比/Pe/σpe/σl6；生命周期放张期间行末追加 `ACTIVE=0`，理论龄期状态仍保留（缺省 `ACTIVE=1`）。3D 非线性阶段在全量平衡中保留初始 Pe 与各阶段 ΔPe 的总和。该开关不建立真实钢束单元；非阶段 `*PRESTRESS` 显式拒绝，2D 演化期间改变已张拉束两端轴向约束也显式拒绝，默认 0 逐位不变。
- **3D 线性施工阶段龄期徐变与 JTG 收缩增量**：`solveModel3DStages()` 支持 `*CREEP PHI0= T0= BETAH= POWER=` 解析曲线与 JTG 3362 `RH= H= FCM= T0= [TS=]` 曲线。阶段 `TIME>0` 时按 `Δφ=φ(t)−φ(t_prev)` 对上一阶段杆端应力施加徐变松弛；阶段同时写 `DPHI` 时 `TIME` 优先，龄期倒退显式报错。JTG `RH/FCM` 混凝土模型未写 `*SHRINKAGE ECS=` 时按附录 C.1 从首次激活龄期至当前阶段逐阶段施加收缩应变增量，收缩应力参与后续 Δφ 松弛；显式 `ECS=` 仍只在首次激活施加一次。未配置龄期曲线或 `TIME=0` 时保持原静态 `PHI/ECS` 与手写 `DPHI` 行为不变。BridgeStudio 3D 多阶段命名作用组合已同步接纳这套曲线并写入 `base_time_effects` 审计。
- **阶段预应力放张/重新激活（opt-in）**：2D/3D `*STAGE` 行新增 `PRESTRESS_OFF=<张拉阶段>:<束号>,...` 与 `PRESTRESS_ON=<张拉阶段>:<束号>,...`，可作用于固定有效系数阶段束、逐节点 `PROFILE` 阶段束，也可与 `STAGEEVOL=1` 联动：固定束按 `-Pe`/`+Pe` 卸载/恢复；`STAGEEVOL=1` 束保留首次张拉 `t0`，放张阶段先演化到本阶段龄期的理论 `Pe(t)` 再施加 `-Pe(t)`，放张期间继续更新理论龄期状态但不向结构追加 `ΔPe`/预应力荷载，重新激活按当前龄期有效力 `+Pe(t)` 恢复且不重开损失时钟。2D 累计荷载中精确抵消/恢复；3D 线性正装按当前构型卸载/重新加载，3D 非线性正装的全量平衡在 `psKeep` 中保留累计等效荷载并追加 `-Pe`/`+Pe`。束号按张拉阶段内输入顺序从 1 编号；非法/未来/不存在引用、同阶段冲突、重复放张、未放张激活、2D `TENDON` 阶段束（含非线性下 `METHOD=AUTO` 按 TENDON 解释）及线性/非线性倒拆均显式拒绝。`example_stage` 遇生命周期正装会跳过仅作诊断的正装-倒拆残差，`--backward` 仍明确报错。默认不写新增键时既有 `.dat`、数值、结果与黄金基线逐位不变。
- 二维分项损失明细（**opt-in，默认关闭**，第十次）：`example_mixed.exe model.dat --loss-detail` 把 `[PRESTRESSLOSS2D]` 段写进 `<stem>.loss.txt`，字段 `NPRESTRESS=<n> BASIS=2d_global` 与 `P<id> SIGMA_CON= SL1=..SL6= SPE= RATIO=` 同 3D 段、12 位有效数字；实现见 `prestress_loss_output_2d.hpp::formatPrestressLossSection2D`，只读 `Model2D::prestressLossDetails`，公式唯一来源仍是 `computePrestressLosses()`，不重算。`--loss-detail-only` **只取明细、不求解、不写 `.result`**，供已有施工阶段结果的主路径之外单独调用（避免覆盖 `.result`）。2D 非阶段束不属于任何施工阶段，段里**不设 `STAGE` 占位、不造阶段号**，`P<id>` 是输入行首的显式束号；不等于 3D 的阶段分项损失。没有 `LOSSREF` 束时写 `ERROR=no_lossref_prestress`，不摆空表、不补零。两个开关都不改 `.result` / 控制台，默认输出逐位不变、回归黄金基线不刷新；BridgeStudio 侧 `prestress_loss_2d.py` 只解析、不现算、不反算。

- 二维内层 Newton 逐迭代过程量（**opt-in，默认关闭**，第十一次）：
  `example_mixed.exe model.dat --newton-detail` 把 `[NEWTON2D]` 段写进
  `<stem>.newton.txt`，`--newton-detail-only` 求解后只写明细、不写 `.result`
  （过程量必须求解后才有，与 `--loss-detail-only` 的「不求解只取明细」不同），
  供已有施工阶段主结果之外单独调用。段格式见
  `newton_output_2d.hpp::formatNewtonSection2D()`：
  `BASIS=2d_global`、`KIND/STATUS`、头部 `NSTEP NITER MAXITER TOL CONVERGED
  RESFIRST RESLAST LINECUTS STEPREFINE LOADRATIO`、逐迭代
  `S <loadStep> <iter> <lambda> <|R|> <|du|> <|Fext|> <alpha> <lineCuts>
  <converged>`，`setprecision(10)` 与 3D `[NEWTON]` 段同源。实现只在
  `fem_2d.cpp::solveModel2DNonlinear` 的循环里 `push_back` **已经算出**的量，
  残差判据、位移增量判据、线搜索、收敛与荷载步细分计算一字未改；2D 用
  直接求解故**不写 `REFACT`**（无符号分解重建），只有一个 tol 同时管残差与
  位移增量故**写 `TOL` 不拆 `TOLF`/`TOLD`**，没有阶段维度故**不设阶段占位**。
  `|du|=0` 表示该次迭代残差已达标、未求解增量，是事实值不是补零。
  只对 `*ANALYSIS TYPE=NONLINEAR` 的模型产生过程量；线性模型写
  `ERROR=no_newton_solution`，不摆空表、不输出零行冒充收敛。两个开关都不改
  `.result` / 控制台，默认输出逐位不变、回归黄金基线不刷新。
  **第十三次起，2D 已有 opt-in 的 `[LENGTH2D]` 平面索长闭合一层力学**
  （`*CABLE_LENGTH2D` 契约、无垂度线性杆、中心有限差分 Jacobian + LM 阻尼
  最小二乘，见 §9.8 末的二维子节）；**第十四次起再有 opt-in 的
  `[OPT2D]` 平面索力优化一层力学**（`*CABLE_OPT2D` 契约、只 `MINMAXM`
  + 显式索力箱、仍 `P ≠ Y` 且不等于 3D `[OPT]`，见 §9.8 末二维子节）。
  本段只覆盖内层 Newton，2D 的 `[LENGTH2D]` / `[OPT2D]` 两层也
  **不等于 3D 的 `[OPT]` → `[LENGTH]` → `[NEWTON]` 三层迭代已移植到 2D**
  （2D 没有 3D 的垂度 / Ernst 等效模量 / 共转成桥态 / 闭式影响矩阵
  `J=M·D`）；过程量只说明数值如何收敛，规范没有 Newton 迭代轮数的
  合格限值，**不是规范合格判定**。BridgeStudio 侧 `newton_2d.py` 只解析、
  不重算 `K·ΔU=R`、不补零。

### 9.8 索长迭代与制造线形几何闭合（`cable_solver`）

成桥态索承体系有两条**互不等价**的外层迭代，由 `.dat` 的 `MODE=` 选择，
都基于共转列式几何非线性内核（`fem_3d_nl.hpp`）：

| MODE | 未知量 | 控制误差 / 判据 | 方法 | 产出 |
| --- | --- | --- | --- | --- |
| `TENSION` | 各索无应力长度 L0 | max 相对索力偏差（无量纲，`tolTension`） | 影响矩阵 `J = ∂T_i/∂L0_j = M·D` 的 Newton，一次分解 + nc 次回代，冻结复用、残差停滞才重建 | 命中目标索力的下料 L0；**不保证线形闭合** |
| `COMPLETION` | 节点坐标偏移 ΔX（预抬高） | `max|ΔX + u|`（m，`tolClosure`） | 低秩 Newton / Woodbury + 回溯线搜索 + 不动点兜底 | 制造线形（预抬高）与成桥态坐标 |
| `STATIC` | 无（给定 L0 一次求解） | 无外层迭代 | 一次几何非线性求解 | 成桥态；`[LENGTH]` 写 ERROR 段 |

要点：

- **索力命中 ≠ 线形闭合**。`TENSION` 的唯一判据是索力相对偏差，成桥弦长
  相对设计弦长的偏差 `geomErr` 只是报告量。实测斜拉桥算例索力收敛到
  ~3e-8，而 `geomErr` 稳定在 0.15 m 左右；需要制造线形必须另跑
  `MODE=COMPLETION`。
- 两种迭代的控制误差**单位不同**（无量纲 / m），不能画在同一根轴上。
- 悬索桥主缆找形是「索多边形找形 → 平衡态弦长闭式反算 L0 → 一次求解」，
  同样没有外层迭代。
- 逐轮过程（误差、弦长偏差、步长、线搜索次数、影响矩阵重建/限幅/兜底
  事件、每索终值、完整 J）写入结果文件 `[LENGTH]` 段，格式见
  `cable_length_output_3d.hpp`；过程量只说明数值如何收敛，**不是设计合格
  判定**。

**这是外层迭代，不是内层。** 每一次 `[LENGTH]` 轮次里都要重跑一次完整的
`solveModel3DNonlinear`（共转列式 Newton + 荷载步）求平衡。内层过程单独写
`[NEWTON]` 段（见 §10）：成桥态只暴露收敛那一轮，非线性施工阶段每阶段
各暴露一段。两层迭代的控制量、未知量与收敛判据都不同，不要混读。

**`P3-3b`：完整形状敏感度（2026-11-09 已实现，默认仍走低秩）**

低秩敏感度 `G = -W·Kc·Bᵀ` 只计入「移动节点 → 索弦长变 → 索力变 →
位移变」，漏掉「梁参考轴方向、无应力长度、局部刚度随参考构形 X 变」以及
「缆索自重外荷载随几何变」。它影响 **Newton 收敛率**，不影响结果正确性：
线搜索按实际闭合误差做 Armijo 判据，不动点步 `ΔX ← -u` 是收敛保证。

实现（都在 `fem_3d_nl.hpp`，不新建力学求解）：

```
平衡      R(X,u) = F_ext(X) - F_int(X,u) = 0
全微分    ∂R/∂X·dX - K_t·du = 0      （K_t = ∂F_int/∂u）
⇒         du/dX = K_t⁻¹·∂R/∂X = -K_t⁻¹·K_shape
其中      K_shape = ∂(F_int - F_ext)/∂X |_{u fixed} = -∂R/∂X
Newton    (I + G_full)·δ = -(ΔX + u)，G_full = du/dX
```

- `crShapeResidual3D()` 固定 `u` 装配 `R`，与 `solveModel3DNonlinear` 的
  `Fext` / `assemble` 逐项同源（节点荷载、弹簧 `k·value`、缆索自重
  `w·Lc/2`、弹簧内力 `k·u`；初应变已在单元内力里）。
- `computeShapeSensitivity3D()` 对每个 `isT` 平动自由度做中心差分
  （默认 h=1e-5 m），只重建受扰动节点相连的 `CRElemData`，是
  `2·nt` 次**装配**而不是 `2·nt` 次非线性求解；再用收敛构形的
  `NLTangent3D` 一次分解 + `nt` 次回代给出 `G_full`。
- **行与列要分开处理**（本轮最重要的口径）：未知量只有节点坐标，所以
  **列**只取 `isT`；但**行必须保留全部自由自由度（含转角、弹性支承）**，
  改变梁参考轴方向会改变端弯矩。只有硬约束行清零（与 `applyDirichlet`
  一致）。初版误把「非 isT 行」一并清零，小模型差分对拍能过，实桥上
  Newton 却退化成线性收敛、比低秩还慢；修正后才恢复二次收敛。
- `K_shape` 不再是 nc 秩 ⇒ 不能用 Woodbury，改为在 `isT` 子空间做
  `nt×nt` 稠密 LU；奇异时显式退到不动点步，由线搜索按实际误差裁决，
  不静默。

`ErectionGeometryOptions3D::sensitivity` / `CompletionStateOptions3D::sensitivity`
三选一，三条路径**只换 G**，线搜索与兜底完全相同：`LowRank`（默认）、
`Full`、`FixedPoint`（G=0）。`cable_solver` 用
`*CABLE_BRIDGE` 的 `SENSITIVITY=LOWRANK|FULL|FIXEDPOINT` 选择，缺省
`LOWRANK`；BridgeStudio 前端不写该关键字，生产结果不受影响。

**验收（`test_shape_sensitivity_3d.cpp`，44/44）**

1. 收敛态自由自由度 `|R|/2P = 3.1e-11`（残差口径同源）；非索锚点列
   `max|K_shape| = 2.14e6 N/m`、自由转角行 `1.81e6 N·m/m`，证明梁参考
   形状项确实存在；`||G_full - G_low||/||G_full||` 实测 **0.17%**
   （源码旧注释「约 20%」是错的）；`σ(I+G_full)∈[0.058,1.17]`，cond≈20。
2. `G_full·v` 与「扰动 X + 完整重求平衡」的 `du/dX·v` 对拍：
   h=1e-2/1e-3/1e-4 三档 L2 相对差均 `3.6e-5`、相关系数 `1.00000000`；
   单自由度方向 `1.7e-8`。
3. 完整 / 低秩 / 纯不动点三条路径收敛到同一解：制造线形差
   `1.6e-13 m`（Full vs LowRank）、`1.4e-11 m`（FixedPoint），索力差
   `5.5e-13` / `7.3e-11`；三条闭合误差都 ≤ `tolClosure`。
4. 默认 LowRank 与「显式 LowRank」的 camber、轮数、闭合误差逐位相同；
   线搜索与不动点兜底未改。

**几何闭合的刚体规范自由度**（本轮发现，见该测试的 `testGaugeFreedom`）：
若整段梁的节点都没有竖向 / 面内转动约束，把参考构形作刚体平移（或绕
固结点转动）δ、位移取 `u = -δ`，当前构形、CR 梁内力、索力全不变，
于是 `(I+G)` 有零空间。此时**成桥构形与索力唯一，但制造线形 ΔX 是一族
解**，不同 Newton 路径会停在同一族的不同点上；实测两路径 camber 差
均值 `-0.6246 m`、去掉该均匀平移后偏差仅 `1.1e-4 m`、成桥构形差
`6.3e-11 m`。实桥的塔墩固结天然打断它；测试模型必须显式固结，否则
「三路径制造线形一致」这条 oracle 本身不成立。

**真实斜拉桥 `MODE=COMPLETION`（48 索、nt=258、TOL=1e-8）实测**：

| 路径 | 轮数 | 逐轮闭合误差 (m) | COMPLETION 耗时 |
| --- | --- | --- | --- |
| `LOWRANK`（默认） | 6 | `0.158 → 3.03e-3 → 8.73e-5 → 2.20e-6 → 5.55e-8 → 1.42e-9` | 317 ms |
| `FULL` | 4 | `0.158 → 1.06e-3 → 5.15e-7 → 9.53e-12` | 720 ms |
| `FIXEDPOINT` | 400 未收敛 | 停滞 `1.98e-3`，每轮 FALLBACK | 63.7 s |

`FULL` 的逐轮比值 `0.0067 → 4.9e-4 → 1.9e-5` 是**二次收敛**，闭合误差
比默认再小 150 倍；但每轮要 `2·nt` 次装配 + `nt×nt` 稠密 LU，
实桥上总耗时仍是默认的约 2.3 倍，且大自由度模型会按 `O(nt³)` 恶化。
`FIXEDPOINT` 停滞说明 Newton 步不可省，兜底只能作安全网。
**结论：四条验收 oracle 全部达标，但默认路径保持 `LOWRANK` 不变**——
它已稳定 6 轮收敛、零 FALLBACK，且代价随索数而非总自由度增长。
需要更高闭合精度、或某算例低秩路径反复兜底时，再显式用
`SENSITIVITY=FULL`。

#### 二维 opt-in `[LENGTH2D]`：平面索长闭合（第十三次，3D 专属口径之外）

> 上面 §9.8 正文全部是 **3D 专属**（共转列式几何非线性内核
> `fem_3d_nl.hpp`、影响矩阵 `J=M·D`、垂度 / Ernst 等效模量、
> `MODE=COMPLETION` 制造线形）。第十三次起 2D 另有一套**独立、opt-in**
> 的平面索长闭合，物理与算法都不等于 3D，只做 `[LENGTH2D]` **一层**。

- **输入契约**：`*CABLE_LENGTH2D`
  ```text
  *CABLE_LENGTH2D
  LENGTH2D=1 TOLT=1e-6 MAXLENITER=20
  <CABLE单元号> <目标索力T*_N>
  ```
  参数行 `LENGTH2D=1` 开启、`TOLT>0` 为唯一判据容差、
  `MAXLENITER>=1` 为最大迭代轮数；目标行逐行给单元号与目标索力 `T*`
  （单位 N，`T*>0`），单元必须存在且为 `CABLE`。**默认不写该段**，
  不写时 `[LENGTH2D]` 段输出 `KIND=none STATUS=not_applicable` +
  `ERROR=no_length_request`，不摆空表。
- **`Lu` 与 `ISTRN`**：`Model2D::Element::Lu` 是独立于几何弦长的
  无应力下料长度（m），与初应变 `ISTRN` **不是同一个量**。
  `Lu<=0`（未指定）时本构逐位不变（`N = E·A/L·ΔL + E·A·ISTRN`）；
  给定 `Lu>0` 时用无垂度线性杆本构 `N = EA·((L-Lu)/Lu + istrn)`。
- **求解**：`fem_2d.cpp::iterateCableLength2D()` 取闭式初值
  `Lu0 = L*/(1+T*/EA)`，用**中心有限差分 Jacobian + LM 阻尼最小二乘**
  迭代求各索 `Lu`（不是 3D 的闭式影响矩阵 `J=M·D`）；唯一判据
  `max|N/T*-1| <= TOLT`，`ERRKIND=tension_rel`（无量纲），
  没有线形闭合 / `geomErr` 判据。
- **CLI 与输出**：`example_mixed.exe <dat> --length-detail` 写
  `<stem>.length.txt` 的 `[LENGTH2D]` 段；`--length-detail-only`
  求解后返回、**不写 `.result`**。段字段按 2D 事实取舍，**不写**
  sag / Ernst / SENS / NJ / J / geomErr / STAGE 占位；`[LENGTH2D]`
  段只写 2D 真实量（索号、`Lu` / 弦长 `L` / 索力 `N` / 目标 `T*` /
  相对偏差、逐轮收敛量，长度单位 m、力单位 N、`tension_rel` 无量纲）。
  默认不带开关时 `.result` / 控制台 / 37 个黄金基线逐位不变、不刷新。
- **与 3D 的物理差异**：2D 是平面无垂度线性杆，没有 3D 的垂度 /
  Ernst 等效模量 / 共转成桥态 / 制造线形预抬高 / 闭式影响矩阵 /
  `[OPT]`→`[LENGTH]`→`[NEWTON]` 三层迭代。第十四次起 2D 另有 opt-in
  `[OPT2D]` 平面索力优化一层（见下节），但 2D 仍无 `SYSGUARD` /
  `MINENERGY` / `J=M·D` 闭式影响矩阵，仍不等于 3D `[OPT]`。过程量只
  说明数值如何收敛，**不是规范合格判定**。BridgeStudio 侧
  `length_2d.py` 只解析、不重算、不补零。

#### 二维 opt-in `[OPT2D]`：平面索力优化（第十四次）

> 上面 §9.8 正文与 §9.9 全部是 **3D 专属**（影响矩阵 `J=M·D`、
> `SYSGUARD` 三判据、`MODE=COMPLETION` 制造线形、垂度 / Ernst 等效
> 模量）。第十四次起 2D 在 `[LENGTH2D]` 之外再有一套**独立、opt-in**
> 的平面索力优化，物理与算法都不等于 3D，只做 `[OPT2D]` **一层**。

- **输入契约**：`*CABLE_OPT2D`
  ```text
  *CABLE_OPT2D
  OPT2D=1 TMIN=200000 TMAX=1500000 TOL=1e-7 MAXITER=120 IRLS=4 ROUNDTOL=1e-5
  2 1000000
  M 1 1
  ```
  参数行 `OPT2D=1` 开启、`TMIN` / `TMAX` 是**必填显式索力箱**
  （`0<TMIN<TMAX`、`BND_SRC=USER`，缺一写
  `ERROR=missing_tension_bounds`、`APPLIED=0`），**绝不猜 3D 的
  `1.5×RIGID`**；`TOL>0` / `MAXITER>=1` / `IRLS` / `ROUNDTOL>0`
  控制求解。索行 `<CABLE单元号> <T0_N>`（`T0>0`、必须为 `CABLE`），
  弯矩行 `M <BEAM单元号> <end=1|2>`（必须为 `BEAM`）。**默认不写该段**，
  不写时 `[OPT2D]` 段输出 `KIND=none STATUS=not_applicable` +
  `ERROR=no_opt_request`，不摆空表。
- **力学口径（用户拍板四项）**：
  1. 目标只做 `MINMAXM`，最小化**用户显式登记的 `BEAM` 单元端弯矩
     集合**的 `max|M|`；内核不自动识别「主梁」、不补零；**不做
     `MINENERGY`**（2D 无裸结构弯曲应变能柔度 `Fm` / 影响矩阵）。
  2. 约束只做显式索力箱 `TMIN` / `TMAX`；2D 无 `DECKLOAD` / 塔顶
     `ΣT·cos` / `SYSGUARD` 三判据，**不造占位**。
  3. 变量 `x=T/Tscale`，经 `Lu(x)=Lgeom/(1+Tscale·x/EA−istrn)` 落到
     `[LENGTH2D]` 的无垂度线性杆本构；**中心有限差分 Jacobian +
     IRLS(p=2/4/8/16) + 投影梯度**，明写「**不是 3D 的 `J=M·D`
     闭式影响矩阵**」，也**不等于 3D `[OPT]`→`[LENGTH]`→`[NEWTON]`
     三层迭代**。
  4. `APPLIED=1` 只表示建议 `T*` 被采纳，命中 `T*` 属 `[LENGTH2D]`
     职责；`[OPT2D]` 只定目标、**不写回 `.dat` / `.result`**；`T` 行
     只是过程量不能当设计索力；峰值不降写 `objective_not_improved` /
     `APPLIED=0`；结构柔性使 `Nfinal ≠ T*`。
- **CLI 与输出**：`example_mixed.exe <dat> --opt-detail` 写
  `<stem>.opt.txt` 的 `[OPT2D]` 段；`--opt-detail-only` 求解后返回、
  **不写 `.result`**。段字段按 2D 事实取舍：`I` 行（逐 IRLS 轮 `p` /
  `max|M|` / 投影梯度步）、`T` 行（每索 `T` / `TMIN` / `TMAX` /
  `BND_SRC`）、`M` 行（每个登记梁端 `M`），及 `STATUS` / `CONVERGED` /
  `CONVBY` / `APPLIED` / `REJECT` 摘要字段；不写 sag / Ernst / SENS /
  NJ / J / geomErr / STAGE 占位。
- **验证与零污染**：`ctest` 7/7（含 `dat_byte_regression` 37/37），
  编译 rc=0。正例 `verify_opt_2d.dat`：`T*=TMIN=200000`、
  `MPEAK0=1304347.826`、`MPEAK=260869.5652`、`APPLIED=1`、
  `CONVERGED=1`；负例 `verify_opt_2d_negative.dat`：
  `objective_not_improved` / `APPLIED=0`。默认 `.dat` / 默认
  `.result` / 默认 HTML 逐位不变、12 格 `DEFAULT_DAT_SHA` 不刷新、
  37 个黄金基线不刷新，双层 opt-in 默认全关。
- **能力边界**：该格 `2D=P` 仍 `P ≠ Y`，2D 缺 `SYSGUARD` /
  `MINENERGY` / 影响矩阵 / 垂度 / Ernst / 共转成桥态 / 三维制造线形，
  **不等于 3D `[OPT]`**；BridgeStudio 侧 `opt_2d.py` 只解析、不重算、
  不补零，`verify_opt_2d.py` 守卫由用户另行编写。

### 9.9 带约束成桥目标索力优化（`OPTIMIZE=1`）

**本节是 3D 专属**：2D 已有 opt-in `[LENGTH2D]` 与 `[OPT2D]` 两层，
但都不等于 3D `[OPT]`→`[LENGTH]`→`[NEWTON]` 三层迭代（2D 无
`SYSGUARD` / `MINENERGY` / `J=M·D` 闭式影响矩阵 / 垂度 / Ernst /
共转成桥态 / 三维制造线形；`[OPT2D]` 仍 `P ≠ Y`）。

`METHOD=RIGID` 与 `METHOD=MINENERGY` 是「按一个固定准则直接算一组索力」；
本节是「给定可行域，求一组更优的索力」。默认 `OPTIMIZE=0` **完全不进入
这条路径**，既有算例的索力口径逐位不变。

力学全部复用内核已有积木，不重跑非线性求解、不在 Python 侧另算一套
索力分配：去掉待定索后的裸结构线性刚度 `K` → 单位索力对 `Ld` →
`Factorization3D::solveMulti` 给 `U = K⁻¹Ld` 与恒载位移 `u0 = K⁻¹Fdl`
→ 弯曲应变能柔度 `Fm = LdᵀU`、交叉项 `g = Ldᵀu0`，以及
`beam3DLocalEndForces` + `beamEndForcesAt` 给出单位索力下的主梁弯矩
影响矩阵 `A` 与恒载弯矩 `M0`。

- **目标**：`MINENERGY`（`min ½TᵀFmT + gᵀT`）或 `MINMAXM`（`min max|M主梁|`，
  IRLS 权重 `w ∝ |M|^(p−2)`，`p = 2,4,8,16` 逐轮压平峰值）。
- **约束**：索力箱约束 `T ∈ [TMIN, TMAX]`；逐塔 `ΣT·cos = 0` 作为
  **软约束罚项**并入二次型。不给 `TMAX` 时程序取
  `1.5 × RIGID 起点最大索力`（`TMAXSRC=DEFAULT_1.5_RIGID`，属程序口径，
  **不是规范限值**）——实测完全不限上界会把 48 索从 0.68~1.40 MN 推到
  0.14~6.67 MN，工程上不可用。
- **起点**：`*CABLE` 段把目标索力全给齐且都为正时从这组索力出发
  （`START=GIVEN`），否则用刚性支承连续梁法解析解（`START=RIGID`）。

**量纲必须归一**：弯矩项 ~(N·m)²、平衡项 ~N²、变量 ~1e6 N，直接拼进
同一个二次型会差十几个数量级。实现用 `x = T/Tscale`、
`Ã = (Tscale/Mscale)·A`、`m̃0 = M0/Mscale` 把目标与约束都缩到 O(1)，
箱约束、步长、收敛判据全在 `x` 空间，输出时还原成 N。早期版本把平衡罚
乘上弯矩项的尺度，罚项比弯矩项大几百倍，实测「二次型收敛了但主梁弯矩
反而变大」；修正后 `balanceScale=0.1` 才是真正的相对权重。

**两组弯矩峰值不是同一个量**：`MPEAK0`/`MPEAK` 是裸结构线性化影响矩阵
口径的优化目标，`MPEAK_FINAL` 是本次成桥态 `[GIRDEREND]` 实际 `max|My|`
（由 `cable_solver` 回填）。实测 `MINENERGY` 下二者方向一致、`MINMAXM`
开塔顶平衡时可能反向。**不得互相相减当作改善量**；未优化基线需另跑
`OPTIMIZE=0` 取 `[GIRDEREND] max|My|` 对拍。

**数学守卫**：若线性化弯矩峰值不降反升，写
`STATUS=objective_not_improved`、`APPLIED=0`，**不把 T\* 写回 `*CABLE`**，
保留原索力口径；`T` 行只是过程量。未收敛也如实写
`STATUS=not_converged`。塔顶平衡与切比雪夫弯矩目标存在实测权衡：
48 索算例 `MINMAXM + OPTBALANCE=1` 会被守卫拦下。

**体系守卫（`SYSGUARD=1`，默认开启）**：目标函数里只有弯矩、约束只有
索力箱，只盯目标会得到「数学收敛、体系不可用」的 T\*——48 索算例
`MINENERGY + OPTBALANCE=0` 把边跨索压到 `TMIN`，索承担桥面恒载从
99.31 % 掉到 89.04 %、同跨相邻索力比从 1.08 涨到 31.98，计算书工程
校核表出现两处不通过。内核在**写回 T\* 之前**用与计算书同一口径
（`100·Σ(T·ez)/DECKLOAD` 与按支座断面分跨的相邻索力比）预估三条判据：
`DECKSHARE > 90 %`、`DECKSHARE ≤ 100 %`（支座不上拔）、
`ADJRATIO ≤ 1.5`。任一不满足就写
`STATUS=system_check_rejected`、`APPLIED=0`、**不写回 T\***，
`REJECT` 列出 `system_deck_share_low` / `system_support_uplift` /
`system_adjacent_jump`；`SYSCHECK_PRED` 是 T\* 预估（守卫依据），
`SYSCHECK_FINAL` 是成桥态实测回填，`APPLIED=0` 时后者标
`ORIGINAL_TENSIONS`（原方案，不是过程量）。
`SYSGUARD=0` 仅供诊断，只记录不拦截（`SYSCHECK=OFF`、`PASS=NA`）；
`DECKLOAD` 缺失或支座断面不足两个时写 `NOT_AVAILABLE`，不假判。
限值可用 `SYSDECKMIN` / `SYSDECKMAX` / `SYSADJMAX` 覆盖。
这三条是体系合理性判据，**不是规范条文**，也不是设计合格判定。
实测 `MINMAXM + MINT=0.30` 三条全过（97.92 % / 748 kN / 1.39），
守卫正常放行，不会误杀可用方案。

优化轮数、收敛率、目标下降幅度都不构成规范意义上的设计合格判定。
段格式、错误码与实测数值见 `input_format_3d.md` 的 `[OPT]` 专节。

### 9.10 成桥态全过程稳定 opt-in（`STABASIS=COMPLETION`，③a 收口）

`cable_solver` 的 `STABILITY=1` + `STABASIS=COMPLETION` 以**成桥态**
为弧长法起点：残差口径是 `R(u,λ)=F0 + λ·Finc − Fint(u)`，`F0` 是
成桥态恒定荷载，`Finc` 只来自 `*STABILITY_LOAD`，λ 与施工阶段荷载
倍率不是同一个量。关键字与结果段见 `input_format_3d.md`。

**③a 修复了 ② 登记的起点不同源缺陷**：`solveCompletionState3D()` /
`iterateCableUnstrainedLengths()` 按值接收 `Model3D`，内部迭代会改写
索 `L0` 与制造线形；主链路若仍拿外部原模型装配 `F0` / `Fint(u0)`，
起点就不闭合（CB3D10 曾出现 `RES0=3.1492e6 N`、首步 λ 为负）。
现在 `CableLengthResult3D` / `ErectionGeometryResult3D` /
`CompletionStateResult3D` 都回传 `Model3D basisModel`（与 `u0` 同源的
最终模型），`cable_solver.cpp` 仅在 opt-in 成桥态且
`MODE=TENSION/COMPLETION` 时用它；`MODE=STATIC` 与悬索桥找形仍用
主链路 `m`。修复后 CB3D10 `RES0=7.4001e-3 N`
（`RES0/|F0|=2.502e-9`），`MODE=TENSION` 的第 22 项
`vshape_tension` 起点 `RES0` 也从 `0.0151 N` 降到 `2.84e-8 N`
（已重新冻结，是真实改进而非浮点噪声）。
`formatCompletionStabilitySection()` 增加自由度结构一致性检查，
不一致写 `ERROR=invalid_initial_state` 而不是静默给出错误路径。

**能力与边界（如实登记）**：

- 第 24 项 CTest 核对的是 CB3D13 悬索桥 5 个 `[ERECTION*]` 段与
  `[STABILITY]` **并列输出、互不污染**（`RES0/|F0|=1.112e-9`、
  26 个平衡点）。`*ERECTION` 是解析索多边形找形，**不提供每个施工
  阶段中间态的 FEM 平衡态与一致切线刚度**；"共存" ≠ "施工阶段
  中间态全过程稳定已实现"。
- 第 25 项 CTest / BridgeStudio `CB3D22_limit_point_vs_ansys` 在同一座
  斜拉桥上只缩塔截面实常数（`TOWER_SCALE=0.012`）、把增量荷载改为
  塔顶 2009 节点 `+X`，用 P-Δ 软化产生真实极限点：FEM 球面弧长
  `NPOINT=553`、`λ_max=1.624941 @ dUX=0.200411`、下降段 207 步；
  ANSYS 18.0 `lp_arc` 两段 `ARCLEN` 得 `λ_max=1.622748`，
  两个 job 均 0 error。因 λ 在极值点后下降，按单调量
  `ΔUX` 插值 λ 逐点对拍。`One indefinite tangent matrix is detected`
  是极值点附近的物理标志，不是求解失败。
- **B3 仍 `P` 不 `Y`**：位移控制 / Riks、分支屈曲与分支切换、初始
  缺陷、材料非线性、动力 snap-through、施工阶段中间态全过程稳定
  均未闭环；③a 只收口「起点同源」「施工阶段段共存」「真实桥梁
  越过极值点」三处（以上为第二十次当时状态）。**更新**：第二十二次（2026-11-16）已把
  「非线性稳定全过程」3D 格由 `P` 推 `Y`，五项力学在 opt-in 探针层均已闭环；详见
  `CHANGELOG.md` 第 350-371 行与 `input_format_3d.md` 第 961-970 行，边界以能力边界矩阵为准。

### 9.11 施工阶段中间态全过程稳定 opt-in（`STABASIS=STAGE`，③b）

③a 之前所有 `[STABILITY]` 路径的起点都是**成桥态**：即便模型里带
`*STAGE` / `*STAGE_LOAD`，它们也只与 `[STABILITY]` 并列输出，并不
改变弧长法的初始状态。③b 增加第三种基准
`STABASIS=STAGE STAGEID=<id>`，把起点放到指定施工阶段的**共转列式
全量平衡态**：

```text
R(u,λ) = F0 + λ·Finc − Fint(u),   u(0) = u_stage
```

`u_stage` 来自 `fem_3d_nl.hpp::solveModel3DStagesNonlinear()` 逐阶段
求解（每阶段只含已激活单元、累计阶段荷载、当前 `L0`）；为此
`NLStageResult3D` 新增 `Model3D model` 回传，让 `F0` 与 `Fint(u0)`
用的是与 `u_stage` 同源的模型。`Finc` 仍只取自 `*STABILITY_LOAD`。
`STAGEID` 找不到对应阶段时写 `ERROR=stage_not_found`，**不静默
降级**为成桥态或参考构形。

输出独立写成 `<stem>_stage_stability.txt`，段头为
`[STAGES]`（逐阶段 `S ID=... NELEM=... NDOF=... U_NORM=...`）+ 
`[STABILITY] BASIS=stage_state` 的 `STAGE=<id> NELEM=<n> NDOF=<n>` 行。
三种 `BASIS` 必须分列：`reference_configuration` 的 `u(0)=0` 且 λ 放大
全部参考荷载；`completion_state` 的 `u(0)=u0`（成桥态）且 `F0` 恒定；
`stage_state` 的 `u(0)=u_stage` 且 `F0` 是**该阶段累计**恒定荷载。

第 26 项 CTest / BridgeStudio `CB3D23_stage_state_vs_ansys` 用 4 节点
3 杆 `TRUSS` 浅拱的三阶段构型验证该口径：阶段 1 激活边杆、
阶段 2 激活中杆、阶段 3 追加荷载，`STAGEID=2` 取 `NELEM=3 NDOF=12`
的中间态（`CTRL0=-0.000952173872` 非零、`RES0/|F0|=6.34e-13`）。
ANSYS 18.0 用 `step1 TIME=1` 求同一阶段平衡态、`step2` 以
`λ = TIME − 1` 施加增量荷载；两个 job 均 0 error，按 `|ΔUY|` 插值
λ 逐点对拍 `worst|Δλ|≈0.0051`。两侧同源给节点 2/3 加 `UX` 导向
约束以消除一阶运动机构，并把轴向应变控制在约 `2e-4`，避免
`LINK180` 默认 Almansi 应变与共转工程应变的系统性差异。
关键字与结果段见 `input_format_3d.md`。

**能力与边界（如实登记）**：`STAGE` 是独立 opt-in，默认路径输出
逐位不变；CB3D23 是研究构型而非真实桥梁施工阶段，也不覆盖 CR 梁 /
索的真实施工工序。位移控制 / Riks、分支屈曲与分支切换、初始缺陷、
材料非线性、动力 snap-through 仍未闭环，因此 **B3 仍 `P` 不 `Y`**（第二十次当时状态）。
**更新**：第二十二次已推 `Y`（见 `CHANGELOG.md` 第 350-371 行），本段保留作历史锚点。

### 9.12 稳定 C ABI 导出（`fem_eigen_c.dll`，v1.3）

`include/fem/fem_eigen_c.h` + `src/fem_eigen_c.cpp` 提供进程内稳定 C ABI
（`FEM_EIGEN_C_ABI_VERSION=1`，语义版本 `1.3.0`），供宿主程序（如
BridgeStudio 的 ctypes 客户端 `fem_eigen_cabi.py`）免起子进程调用：

| 导出 | 功能 | 产物一致性 |
|---|---|---|
| `fem_eigen_c_solve_3d` | 3D 线性（阶段模型经 `readModel3DStages` 链） | summary 与 `example_3d_grillage.exe` 逐字节一致 |
| `fem_eigen_c_solve_3d_nonlinear` | 3D 几何非线性施工阶段（共转 CR + Newton） | `.nlstage.txt` 与 `example_3d_stage_nl.exe` 逐字节一致；未收敛仍写出结果，调用方按诊断 `converged` 判别 |
| `fem_eigen_c_solve_2d` | 2D 线性（`SimplicialLDLT`） | `.result` 与 `example_mixed.exe` 逐字节一致 |
| `fem_eigen_c_solve_2d_stage` | 2D 施工阶段（`solveModel2DStages`）+ 可选疲劳退化明细 | `_stages.txt` 与 `example_stage.exe` 逐字节一致；`.stage.fatigue.txt` 与 `--fatigue-detail` 一致（v1.3 增补） |

诊断走结构化 JSON（`kind` / `solver` / `dofs` / `version` 等），C++ 异常
不跨 ABI（错误经 `fem_eigen_c_last_error` 与稳定返回码暴露，
`fem_eigen_c_free_string` 释放）。MinGW 静态链接运行库，无第三方 DLL。
**边界**：2D 导出与 exe 主口径同为线性解，2D 非线性不在列；C ABI 是可选
进程内入口，默认求解链路仍走 exe。CTest `c_abi_surface` / `c_abi_nonlinear`
/ `c_abi_2d` / `c_abi_2d_stage` 逐字节对拍与负向（缺失输入/NULL 参数）全覆盖。

### 9.13 2D 疲劳循环退化（`*STAGE FATIGUE=1` + `*FATIGUE2D`，opt-in）

唯象循环退化：按显式应力谱档与显式 S-N 曲线做 Palmgren-Miner 线性累积损伤
`D = Σ n_i/N_i`，对 `FATIGUE=1` 阶段已激活单元施加 `E_eff = E·(1−D)` 并重解
阶段；折减在后续阶段保持。`*FATIGUE2D` 由一条 S-N 参数行
（`SNC`/`M`/`NC`，可选两段折线 `DSD`/`ND`/`M2` 与截止限 `DSL`，应力单位 Pa，
与 BridgeStudio `fatigue_sn.SNCurve` 同口径）与若干 `ELEM`/`DSIG`/`N` 谱档行
组成；同一单元可多档，D 求和；累计 D≥1 拒绝（`E_eff` 非正）。
`example_stage.exe --fatigue-detail` 写 `<stem>.stage.fatigue.txt` 的
`[FATIGUE2D]` 段（逐单元 `DAMAGE_STAGE`/`DAMAGE_TOTAL`/`E_BASE`/`E_EFF`），
C ABI `fem_eigen_c_solve_2d_stage` 同源写出。默认两处关键字都不写时读入、
求解与输出逐位不变。**边界**：唯象刚度折减，不构成规范疲劳验算；不内置 S-N
取值与交通谱；单阶段 + 单条全局曲线；倒拆不消费；未含平均应力修正、次序效应、
裂纹扩展与连接细节。格式见 `input_format.md`「施工阶段」。

## 10. 输出与可视化

- 二维 `example_mixed`：写 `<模型名>.result`（节点位移、单元内力、单元应力、支座反力）。
- 二维 `example_viz`：额外生成 `*_model.svg`、`*_disp.svg`、`*_moment.svg`、`*_shear.svg`、`*_stress_top/bottom.svg` 等矢量图。
- 三维 `example_3d_grillage`：写 `*_summary.txt`（位移包络、梁内力包络、成桥态恒载/活载内力、施工阶段索力与预应力、冲击系数，以及 `modal` 段：前 8 阶自振频率/周期/参与质量/节点振型；质量全为零时写 `ERROR=no_mass`）。无 `*STAGE` 的非阶段静力模型自动走静态回退并以 `STAGE1` 写同一组成桥/包络/活载结果；含 `*STAGE` 时仅按阶段输入求解。`LOSSREF` 路径另写 `stage prestress loss` 段（JTG 3362-2018 §6.2 的 σl1~σl6 / σpe / 有效比），只给 `LOSS=` 的束不写。成桥态索承体系 `cable_solver` 的对应段是 `[MODAL]`（12 阶，成桥态一致切线刚度）。段格式见 `modal_output_3d.hpp`。
- 线性屈曲：`example_3d_grillage` 另写 `buckling` 段（前 6 阶 `L <i> <λ> <Pcr_kN>`、`REF` 行的参考荷载与几何刚度诊断、`STATUS`）。参考荷载 = 成桥态构型 + 成桥态恒载合力（阶段增量累加），`Pcr = λ·Σ|Fi|`；`STATUS=no_compression` 表示参考荷载下无受压杆件、本就不存在压屈模态，不是求解失败。`cable_solver` 写 `[BUCKLING] ERROR=nonlinear_state_not_supported`：共转列式成桥态的切线刚度已含几何刚度，线弹性 λ 不适用，需另做非线性稳定全过程分析。段格式与口径见 `buckling_output_3d.hpp`。
- **λ 不是规范稳定安全系数**：JTG 3362 没有 λ 的合格限值；线性屈曲不含初始缺陷、材料非线性与几何非线性，是真实稳定承载力的上限。构件稳定按 §5.3 的稳定系数 φ 另行验算。
- 带约束成桥目标索力优化另写 `[OPT]` 段（`OPTIMIZE=1` 时）：
  `OBJECTIVE/START/NCABLES/NMOMENTS/NBALANCE/IRLS/NITER/CONVERGED/CONVBY/
  APPLIED/TMIN/TMAX/TMAXSRC` + `I`（逐轮）与 `T`（逐索）。`MPEAK_KIND=
  LINEAR_BARE` 与 `MPEAK_FINAL_KIND=GIRDEREND_FINAL` 分列两种弯矩口径；
  `APPLIED=0` 表示 T\* 未写回。默认 `OPTIMIZE=0` 写
  `ERROR=no_optimization_requested`。段格式见 `cable_opt_3d.hpp` 与
  `input_format_3d.md`。
- 成桥态索承体系 `cable_solver` 另写 `[LENGTH]` 段：`KIND=cable_length`
  （MODE=TENSION 的索长迭代，`ERRKIND=tension_rel`，含完整 `NJ` + `J` 影响
  矩阵）或 `KIND=erection_geometry`（MODE=COMPLETION 的几何闭合，
  `ERRKIND=closure_m`，不产出 J）；每轮 `I` 行、每索 `E` 行与
  `SENS` 诊断见 §9.8。`MODE=STATIC` / 悬索桥找形写
  `ERROR=no_iteration_static_mode` / `no_iteration_suspension_formfinding`：
  本来就无外层迭代，不是求解失败。段格式见 `cable_length_output_3d.hpp`。
- 内层共转列式 Newton：`cable_solver` 写 `[NEWTON]`（最终成桥态那一次
  平衡），`example_3d_stage_nl` 在 `<stem>.dat.nlstage.txt` 的每个
  `STAGE` 块里各写一段并带 `STAGE=<id>`。段内是
  `NSTEP/NITER/MAXITER/TOLF/TOLD/CONVERGED/REFACT/RESFIRST/RESLAST`
  + 逐迭代 `S` 行（荷载步、步内迭代、λ、|R|、|du|、|Ftarget|、
  重建分解、本步收敛）。收敛判据是残差**或**位移增量二选一，每个
  荷载步都要满足；换步时残差允许跳升。段格式见
  `newton_output_3d.hpp`。线性内核链路不产出此段，下游应写
  `no_newton_section` 说明，不摆空段。
- 三维 `example_3d_beam_live`：写 `*_live_envelope.csv`（轴力/弯矩/剪力/应力/双力矩包络）。

## 11. 常见问题

- **报“零刚度自由度”**：存在未约束、且未被任何单元连接的自由度；检查 `*BOUNDARY` 是否约束了全部刚体模式（二维梁纯桁架节点的 θ，三维纯轴向节点的转动分量会自动处理，但刚体平动/转动仍需手动约束）。
- **`CABLE` 全部退出导致奇异**：索的初应变或荷载方向有误，检查 `ISTRN` 与荷载符号。
- **非线性不收敛**：放宽 `TOL`、增大 `MAXITER`，或改用 `--solver LU`。
- **三维斜杆结果异常**：确认使用的是修复后的构建（早期版本三维梁坐标变换矩阵被转置，斜杆刚度算错）。
- **CHOLMOD 不可用**：确认 CHOLMOD 与编译器同属 mingw64，且 `PATH` 含 `C:\msys64\mingw64\bin`。

### B2c 龄期耦合的使用边界

需要让无应力曲率 κ0 随混凝土龄期折减时，在 `*CREEP` 段写
`K0COUPLE=1 K0T=<tκ>`；需要逐单元不同加载龄期时，在 `*EN` 行写
`K0T=<tκ>`。内核用 `φκ(t)` 统一更新 `Eeff`，并保证 κ0 固端矩与刚度
同源；自由弯曲位移不会因 `χφ` 变化而漂移。开启后不要再写 `*STAGE DPHI=`
来表达同一批应力的徐变松弛，否则口径重复；旧工程未写开关时行为逐位不变。
本项只验证单元级 opt-in 能力，能力矩阵仍按 `P` 管理。
