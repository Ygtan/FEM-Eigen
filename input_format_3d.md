# 三维梁格输入格式说明

三维模块目前使用 `fem_3d.hpp`，支持三维桁架 `TRUSS` 和三维梁 `BEAM`。

## 单位

长度：m，力：N，弹性模量/应力：Pa。

## 节点

```text
*NODE
1 0.0 0.0 0.0
2 1.0 0.0 0.0
```

## 单元类型

```text
*ET
1 TRUSS
2 BEAM
3 BEAM7
```

- `BEAM`：6 自由度常规梁（圣维南扭转，`J`）。
- `BEAM7`：7 自由度薄壁梁（每节点多一个翘曲率 `φ=dθx/dx`），用于薄壁开口截面
  的约束扭转；需在 `*R` 中给出翘曲常数 `IW`（扇形惯性矩）。

## 材料

```text
*MP
1 E=200e9 DENS=7850
```

- `E`：弹性模量。
- `DENS`：材料密度 kg/m³（用于质量矩阵/自振频率与自动自重；缺省 0）。

## 实常数

桁架：

```text
*R
1 A=0.001 ISTRN=0.001
```

梁：

```text
*R
1 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9 WT=1e-4 WB=1e-4 WY=1e-4 WTORS=2e-4 ISTRN=0.0001 ADDMASS=0
2 A=0.01 IY=1e-8 IZ=1e-8 J=1e-8 G=80e9 IW=1e-10
```

- `WT`/`WB`：绕 z 轴（竖向弯曲 Mz）的上/下缘截面模量。
- `WY`：绕 y 轴（水平弯曲 My）的截面模量；用于 `LEFT`/`RIGHT`/`MAX`/`MIN` 应力分量。
- `WTORS`：扭转截面模量 `J/r_max`；用于 `TORSION` 扭转剪应力 `τ=T/WTORS`。
- `ADDMASS`：附加线质量 kg/m（质量矩阵用；缺省 0）。
- `IW`：翘曲常数（扇形惯性矩 m⁶）；仅 `BEAM7` 使用，缺省 0 即退化为圣维南扭转。
- `ALPHA` / `H`：线膨胀系数（1/℃）与梁截面高度（m）；规范折线温度梯度
  `*TEMP_PROFILE` 必需，供 3D 梁单元把温度积分成热轴力/热弯矩。
  两者也可在 `*EN` 行尾单元级覆盖。

索（`CABLE`）：

```text
*R
3 A=0.006 W=462.051 L0=99.923490771
```

- `W`：索单位长度重量 **N/m**（不是密度）。用于浅垂度弹性悬链线的
  垂度缩短量 `s(T)=w²Lh³/(24T²)`、Ernst 等效弹模
  `Eeq=E/(1+w²Lh³EA/(12T³L0))` 与索自重外荷载；**缺省 0 = 关闭垂度
  与 Ernst 修正**，索退化为直杆。生成器侧对应 `cable_dens × A × g`。
  注意它与 `*MP` 的 `DENS`（质量矩阵/自振用）不是同一个量。
- `L0`：无应力（弧）长度 **m**，缺省 0 时由几何弦长代替。ANSYS 对标侧
  对应 `INISTATE,SET,DTYP,EPEL` + `INISTATE,DEFINE,<e>,,EPEL,X,eps`。
  与 `*R ... ISTRN=`（初应变预张紧）含义不同，不可互相替代。
- 两类字段都支持**单元级覆盖**：`*EN,<id>,<n1>,<n2> W=<值> L0=<值>`。
  每根索的 W/L0 本来就各不相同，只靠 `*R` 共享一份会逼得同类索拆成
  多个实常数。单元级覆盖优先于实常数。
- 解析位置：`fem_3d.hpp` 的 `readModel3D`（`*R` 段与 `*EN` 后缀），
  闭式本构见 `cableTensionFromChord` / `cableUnstrainedLengthForTension`，
  Ernst 模量见 `fem_3d_nl.hpp::cableErnstModulus`。

> 端到端 ANSYS 对标见 `tests/benchmark/cable_sag_ansys_3d/`：ANSYS LINK180
> 是**无垂度**轴向杆，必须用分段索链 + 节点自重才能独立验证 `W>0` 的效应。

## 单元生成

```text
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
```

### 单元级无应力曲率（`K0Y=` / `K0Z=`，opt-in）

`*EN` 行可追加**成桥态无应力曲率**（单位 **1/m**，默认不写 = 0 = 现行为）：

```text
*EN,1,1,2 K0Z=0.001           # 绕局部 z 轴的无应力曲率
*EN,2,2,3 K0Y=-0.0005 K0Z=0   # 绕局部 y / z 两向
```

语义与力学：

- κ0 是**制造 / 设计给定**的无应力（应力自由）曲率，程序**不反算**、不从
  位移或内力反推；只把它当成单元的初始构形属性。
- 常曲率 κ0 的等效固端力为局部 `f_eq(θz₁)=−EIz·κ0z`、`f_eq(θz2)=+EIz·κ0z`
  （`θy = −dw/dx` 侧同式），经 `Tᵀ` 转全局后并入
  `elementEquivalentLoad3D()`；该函数同时供组装 `F0` 与端内力恢复，因此
  `K·u = f_ext + f_eq`、端内力自动为 **`M = EI(κ − κ0)`**。零外荷载时
  `K·u0 = f_eq` 精确成立，单元自平衡。
- 只支持 `BEAM`；写在 `TRUSS` / `CABLE` / `BEAM7` 上、或值非有限 → 显式
  `throw`。`κ0 = 0` 时该字段不参与任何计算，既有结果逐位不变。
- `L0`、`J`、几何坐标都不因该字段改变（不移动节点）。
- 共转列式（几何非线性）同一份 `K0Y=/K0Z=` 亦生效：`CRElemData` 读取 κ0，
  在局部端力 `q` 上追加与上面同式的固端矩，并把含 κ0 的 `q` 送进解析
  几何刚度；`χφ` 第一版按「总 χφ 同源」处理（`Eeff=E/(1+χφ)` 同时进
  刚度与固端矩），自由弯曲自平衡时 Eeff 消去。K0 与材料非线性纤维梁
  组合显式拒绝。
- 未覆盖：真实制造参数；龄期增量 `dphi` 与 κ0 的松弛耦合；全桥 `My`
  的 ANSYS 非线性对拍。

输出（opt-in，独立文件，默认不写）：

```text
example_3d_report.exe model.dat --curvature-detail
  -> model.curvature.txt

[UNSTRESSED_CURVATURE]
BASIS=unstressed_curvature_fem_only
NELEM=1
1 K0Y=0 K0Z=0.001 EIY=34500000000 EIZ=34500000000 M0Y=0 M0Z=34500000
```

没有单元设置 κ0 时写 `ERROR=no_curvature_elements`，不摆零值冒充「曲率为 0」。
该文件与 `.report.txt` 相互独立，不影响既有段与解析器。

### 3D Timoshenko 剪切变形梁（`SHEAR3D`，opt-in）

模型级开关默认关闭；旧 `.dat` 不写本段时仍为 Euler-Bernoulli 梁，结果逐位不变：

```text
*SHEAR3D
ENABLE=1
```

也接受等价简写 `*SHEAR3D 1` / `*SHEAR3D=1` / `ENABLE=0`（关闭）。

有效剪切面积在 `*R` 给出（单位 m²），或用剪切修正系数 × 面积：

```text
*R
1 A=0.18 IY=0.00135 IZ=0.0054 J=1e-5 G=1.25e10 ASY=0.15 ASZ=0.15
2 A=0.18 IY=0.00135 IZ=0.0054 J=1e-5 G=1.25e10 K=0.8333333333
```

- `ASY` / `ASZ`：分别抵抗局部 `Vy` / `Vz` 的有效剪切面积。
- `KY` / `KZ`：剪切修正系数，内部折算为 `KY·A` / `KZ·A`；
  `K` 为二者同值简写。
- 四者也可写在 `*EN` 行尾覆盖实常数。同一方向同时给 AS 与 K、
  缺项、非正值、非有限值、非 BEAM 单元挂这些字段 → 显式 `throw`。
- 剪切参数 `Φ=12EI/(G·As·L²)`：`ΦZ` 用于 v-θz（AsY），
  `ΦY` 用于 w-θy（AsZ）。`E` 取含徐变的 `Eeff`。
- 线性装配、杆端力恢复与共转链共用同一张 `Kl12`；opt-in 下质量矩阵
  改用 ρA/ρI 线性一致质量（平动 ρA、转动 ρIy/ρIz/ρIx）。
- 明细输出：`example_3d_report.exe model.dat --shear3d-detail` 写
  `model.shear3d.txt`，默认不写；未开启时写 `ERROR=shear3d_disabled`。

## 约束与荷载

```text
*BOUNDARY
1 1-6 0.0

*CLOAD
2 2 -1000.0
```

`*BOUNDARY` 行格式：`<节点> <dof 或 a-b> [值] [K=<刚度>]`。第四列 `K>` 即弹性支承：
该自由度接刚度 `K` 的接地弹簧，`<值>` 为弹簧基准位移（通常 0）。

```text
*BOUNDARY
1 1-6 0.0
10 2 0.0 K=2.0e6    ! 节点10 的 v 由竖向弹簧支承
```

### 非阶段静力荷载（无 `*STAGE` 模型）

不含 `*STAGE` 的三维静力模型可直接使用下列顶层荷载段；`solveModel3D()` 全量消费，
`example_3d_grillage` 会自动回退为静态求解并把结果包装成单阶段 `STAGE1` 输出，
不再因阶段列表为空而写出空摘要或静默全零。

```text
*CLOAD
2 3 -5000.0                         # <节点> <dof> <F>

*ELEMENT_LOAD
1 GZ -1000.0 -1000.0                # <单元/区间> <GX|GY|GZ|LX|LY|LZ> <q_i> <q_j> (N/m)

*GRAVITY
0 0 -9.81                           # <gx> <gy> <gz> (m/s²)

*SELF_WEIGHT
ALL MASS 100.0                      # <ALL|单元号> <RHO|MASS> <value>；RHO 为 kg/m³，MASS 为 kg/m

*TEMPERATURE
10.0                                # 全模型均匀温差 ℃

*ELEMENT_TEMPERATURE
1 GRADIENT 5.0                      # <单元/区间> <UNIFORM|GRADIENT> <dT ℃>
```

- `*CLOAD`、`*ELEMENT_LOAD`、`*GRAVITY`、`*SELF_WEIGHT` 与温度/折线温度梯度可同时
  出现并叠加；`*TEMP_PROFILE` 仍按「规范折线温度梯度」节的顶层写法使用。
- 该组顶层荷载只在无 `*STAGE` 模型中进入阶段求解主链。含 `*STAGE` 时，顶层
  `*ELEMENT_LOAD` / `*GRAVITY` / `*SELF_WEIGHT` / `*TEMPERATURE` /
  `*ELEMENT_TEMPERATURE` / `*TEMP_PROFILE` 在 `readModel3D()` 读完整份文件后显式拒绝，
  请改用逐阶段的 `*STAGE_ELEMENT_LOAD` / `*STAGE_GRAVITY` / `*STAGE_SELF_WEIGHT` /
  `*STAGE_TEMPERATURE` / `*STAGE_ELEMENT_TEMPERATURE` / `*STAGE_TEMP_PROFILE`。
- 顶层 `*CLOAD` 在含 `*STAGE` 的单阶段一次成桥模型中可作为线性报告器双写通道保留；
  阶段求解器只读各阶段 `*STAGE_LOAD`，不会把顶层 `*CLOAD` 重复叠加进阶段结果。

### 三维梁端释放 `*RELEASE`（opt-in，对标 Midas `FRAME-RLS`）

对三维 `BEAM` 单元端部自由度做静力凝聚，使被释放的杆端内力恒为 0。
支持线性静力、线性施工阶段、模态与线性屈曲；`BEAM7`、三维非线性、稳定
路径、索力优化等其他默认调用共用刚度入口的高级路径仍显式拒绝。

```text
*RELEASE
1 J MY
2 I MY
1-4 J VZ MZ
```

行格式：`<单元号/区间/逗号列表> <I|J|1|2> <分量...>`（如 `1-4`、`1,3,5-8`）。端部 `I`/`1` 对应局部自由度
0..5，`J`/`2` 对应 6..11；局部自由度排列为
`[u1,v1,w1,θx1,θy1,θz1,u2,v2,w2,θx2,θy2,θz2]`。

| 分量 | 别名 | 释放的局部自由度 | 含义 |
| --- | --- | --- | --- |
| `N` | `FX` | 0 / 6 | 局部轴向力（拉压） |
| `VY` | `FY` | 1 / 7 | 局部 y 向剪力 |
| `VZ` | `FZ` | 2 / 8 | 局部 z 向剪力 |
| `T` | `MX` | 3 / 9 | 扭矩 |
| `MY` | — | 4 / 10 | 绕局部 y 轴弯矩 |
| `MZ` | — | 5 / 11 | 绕局部 z 轴弯矩 |

同一单元同一声明重复写同一分量会按去重处理；未知分量、非法端部、不存在的
单元、非 `BEAM` 单元（含 `BEAM7`）在解析期报错。

**力学语义**：对单元的 12×12 局部刚度 `Kl` 与局部等效荷载 `Fq`，按释放集
`r` 与保留集 `f` 分组做静力凝聚：

```text
Kc = Kff − Kfr·Krr⁻¹·Krf
Fc = Ff  − Kfr·Krr⁻¹·Fr
```

凝聚后的 `Kc/Fc` 写回完整 12 个自由度（释放行列置 0），再做坐标变换装配；
`Krr` 奇异（释放组合形成机构）时显式报错。该规则同时用于：

- 单元刚度（含分布荷载/自重、温度梯度/无应力曲率等一致节点荷载）；
- 收缩/初应变等效荷载（`ISTRN`/`ECS`/`*STAGE_SHRINKAGE`）；
- 杆端内力恢复：由保留端位移反算释放端内位移
  `ur = Krr⁻¹·(Fr − Krf·uf)`，再计算 `Kl·ul − Fq` 并把释放分量强制为 0；
- 线性施工阶段的收缩端力回算：按凝聚后的局部收缩荷载扣除，释放 `N` 时该梁
  不传递轴力，收缩不产生轴力。

**内铰自动约束**：两侧梁端同时释放同一转动方向（如 `1 J MY` + `2 I MY`）
会使中间节点的该转动自由度失去刚度。如果该节点没有节点弯矩，装配时自动补
零约束；如果仍施加了节点弯矩，则显式报错而不是静默吞掉荷载。该自动约束只在
模型含 `*RELEASE` 时启用，无释放模型的既有零刚度诊断逐位不变。

**模态/屈曲**：`computeNaturalFrequencies3D()` 与 `computeBucklingResult3D()`
通过同一释放变换 `C` 对刚度 `K`、一致质量 `M`（Guyan 静力凝聚）和几何刚度
`Kg` 做 `CᵀFC` 凝聚；释放端对应内力/自由度保持 0。`BEAM7` 暂不支持释放。

**限制**：三维非线性静力/非线性阶段、稳定路径、索力优化等其他默认调用
`assembleStiffness3D()` 的高级路径仍显式拒绝 `*RELEASE`（模态/屈曲专用入口
显式允许释放）；默认不写 `*RELEASE` 时
`.dat` 输出与既有数值结果不变。3D 释放当前通过闭式解与独立静力对拍验证，
尚未做 Midas `*FRAME-RLS` 本体逐值对拍。三维含阶段模型仍沿用既有荷载边界：顶层
`*ELEMENT_LOAD`/`*GRAVITY`/`*SELF_WEIGHT`/`*TEMPERATURE`/`*ELEMENT_TEMPERATURE`/
`*TEMP_PROFILE` 不在阶段模型中使用，阶段分布荷载用 `*STAGE_ELEMENT_LOAD`、阶段重力/
自重用 `*STAGE_GRAVITY`/`*STAGE_SELF_WEIGHT`、阶段温度用 `*STAGE_TEMPERATURE`/
`*STAGE_ELEMENT_TEMPERATURE`/`*STAGE_TEMP_PROFILE`。无 `*STAGE` 的非阶段静力模型则
消费顶层荷载并由 `example_3d_grillage` 静态回退输出单阶段摘要（见「非阶段静力荷载」）。车道活载方面，
释放模型可使用显式 `IMPACT=1+μ`，也可缺省/写 1.0 由释放模态基频自动求
冲击，计算活载内力包络与完整状态影响线。

### 约束方程 `*CE`（索鞍顶推，opt-in）

> 与 2D `input_format.md §7.10` 同语法，自由度上限从 3 扩到 6。
> 只在 `.dat` 含 `*CE` 段时启用；无此段时内核装配零开销、既有算例逐位不变。

一条约束方程表达线性位移耦合：

```
c1·u(n1,d1) + c2·u(n2,d2) + ... + cn·u(nn,dn) = b
```

其中 `u(node,dof)` 为节点 `node` 第 `dof` 个自由度位移，三维 `dof ∈ 1~6`
（1=UX 2=UY 3=UZ 4=ROTX 5=ROTY 6=ROTZ），`b` 为常数项（顶推量写在这里）。

格式（罚系数段可省略，缺省 `PENALTY=1e12`；给出 0 或负数时内核按
结构最大对角刚度 ×1e8 自适应）：

```text
*CE_PARAMETER
PENALTY=1e12
*CE
<id> <b> <node1> <dof1> <coef1> <node2> <dof2> <coef2> ...
*CE
<id> <b> <node1> <dof1> <coef1> ...
```

**罚函数装配**（与 2D 一致）：势能 `Π=½·p·(Σci·ui−b)²`，对 `uk` 求导得
`K[k][j] += p·ck·cj`（CE 内所有项两两配对）、`F[k] += p·ck·b`。
装配同时更新 `K0/F0`，故支座反力包含 CE 贡献。约束精度约为罚刚度/结构刚度
之比（默认 1e12 对 ~1e10 结构刚度，相对误差约 1e-4）。

**dof 有效性**：梁节点（连 BEAM）可用 1~6；纯桁架/索节点只有 1~3。
越界 dof 与重复编号会在解析/校验阶段报错并给出行号或编号。

**索鞍顶推（口径 C）**：每塔 6 条 CE，把塔顶结构节点 T、索鞍孤立节点 S、
主缆端节点 C 耦合为「主缆端相对塔顶纵向滑移 Δ」：

```text
CE1: UX(S) − UX(T) = Δ     ! 索鞍相对塔顶顶推 Δ
CE2: UX(C) − UX(S) = 0     ! 主缆端随索鞍滑移（缆鞍固结）
CE3: UY(S) − UY(T) = 0     ! 索鞍随塔（横向）
CE4: UZ(S) − UZ(T) = 0     ! 索鞍随塔（竖向）
CE5: UY(C) − UY(T) = 0     ! 主缆横向力传塔
CE6: UZ(C) − UZ(T) = 0     ! 主缆竖向力传塔
```

净效果 `UX(C) − UX(T) = Δ`。顶推时主缆端节点 C 与塔身顶节点 T 故意拆开，
塔仍经 CE 参与受力，故悬索找形对 `TOWER1/TOWER2` 的「必须有梁单元」校验在
`m.ces` 非空时豁免（空 CE 时校验不变）。

### 规范折线温度梯度：`*TEMP_PROFILE` / `*STAGE_TEMP_PROFILE`

3D 与 2D 共用 `temperature_profile.hpp` 的折线温度积分，只作用于 `BEAM`
（`BEAM7` 暂不支持折线温度）。温度沿梁局部竖向分布，深度 `z` 自截面顶面向下：
`z=0` 为 `T1`、`z=A` 为 `T2`、`z=B` 为 0；`B≤0` 时取 `H`。反温差直接
写 `T1/T2` 同乘 -0.5。`A` 是程序字段（`T2` 深度，规范通常 0.10 m），
`B` 是规范归零深度 `A_std`（程序符号与规范符号不同）。

无阶段模型写顶层：

```text
*TEMP_SECTION
1 0.00 8.0
1 0.25 8.0
1 0.25 0.8
1 1.75 0.8
1 1.75 8.0
1 2.00 8.0

*TEMP_PROFILE
1-4 T1=14.0 T2=5.5 A=0.10 B=0.30 H=2.00
```

- `*TEMP_SECTION` 行格式 `<REAL号> <z> <width>`，按实常数号查找；必须覆盖
  `z=0..H`、`z` 单调不减、宽度非负，相邻同 `z` 点表示宽度突变。
- 未给 `*TEMP_SECTION` 时按等效矩形宽度 `b=A_sec/H`（`A_sec` 为实常数 `A`）
  积分；公式为 `N=E_eff·α∫T(z)b(z)dz`、`M=E_eff·α∫T(z)(H/2-z)b(z)dz`。
- 显式选择器必须引用存在且为 `BEAM` 的单元，缺 `ALPHA`/`H` 的参与梁会报错；
  `ALPHA=0` 的梁不产生热荷载。
- 线性求解把 `(-N,+N)` 与 `(-M,+M)` 作为局部等效节点力；共转非线性将其
  换算成初始轴向应变与绕局部 y 轴的初始曲率。

含 `*STAGE` 的模型禁止顶层 `*TEMP_PROFILE`，必须在对应阶段写：

```text
*STAGE_TEMP_PROFILE
2 1-4 T1=14.0 T2=5.5 A=0.10 B=0.30 H=2.00
```

线性阶段求解是增量法：每行只在本阶段施加一次，成桥态按阶段累加；非线性
阶段求解会把已施加温度固化到当时激活的 `BEAM` 并保留到后续阶段，不会污染
后来新激活构件。`ALL` 也只固化到本阶段已激活的梁。多个阶段重复写同一行会
逐阶段叠加温度增量；若需要覆盖中间阶段，只在温度开始作用的阶段写一次，后续
求解会保留；若只关心成桥态，可只写最终阶段。3D 正装阶段支持该段，线性/非线性
倒拆均显式拒绝它。

## 徐变收缩

```text
*CREEP PHI=2.0 CHI=0.8
*SHRINKAGE ECS=3.0e-4
```

- 静态 `PHI=` 以 `Eeff=E/(1+χφ)` 折减全模型刚度；`*SHRINKAGE ECS=` 是
  显式自由收缩初应变，在单元首次激活时施加一次（`STS`/`K0COUPLE` 以
  下节为准）。
- 阶段龄期徐变曲线（二选一）：解析式
  `*CREEP PHI0=2.0 T0=7 BETAH=700 POWER=0.3 CHI=0.8`，或 JTG 3362 附录 C
  `*CREEP RH=55 H=200 FCM=40 T0=7 [TS=7] CHI=0.8`（`H` 为统一理论厚度 mm；
  省略 `H` 时逐 BEAM 用实常数 `*R ... HTH=mm`）。配置这类曲线后，在线性
  3D 阶段写 `TIME>0` 即按 `Δφ=φ(t)−φ(t_prev)` 对上一阶段已积累梁端应力施加
  徐变松弛；`TIME` 与手写 `DPHI=` 同阶段并存时 `TIME` 优先（与非线性 3D
  路径一致）。目标龄期 `TIME` 须单调不减，倒退显式报错；首个没有正前一龄期
  的阶段 `Δφ=0`，本阶段新加载荷载从下一正龄期阶段开始发展徐变。
- JTG `RH/FCM` 曲线在未显式写 `*SHRINKAGE ECS=` 时，同时按附录 C.1 对
  BEAM 施加龄期收缩增量：首次激活龄期记为 `t_birth`（阶段 `TIME`，缺省
  `T0`），当前阶段按 `εcs(t,t_birth)` 与已施加累计值之差进入本阶段收缩
  初应变；`TS` 缺省取 `T0`。收缩引起的杆端应力进入后续阶段应力状态，会随
  后续 `Δφ` 一起发生徐变松弛。显式 `*SHRINKAGE ECS=` 仍优先，只在首次激活
  时施加一次。
- 未写 `PHI0`/JTG 曲线或阶段 `TIME=0` 时保持旧口径：只用静态 `PHI`/
  `SHRINKAGE ECS` 与手写 `*STAGE DPHI=`，既有 `.dat` 数值结果不变。

## 施工阶段

```text
*STAGE
1 ACTIVE=1,2
2 ACTIVE=3

*STAGE_LOAD
2 NODE=2 DOF=2 VALUE=-1000.0
```

`*STAGE` 行内除 `ACTIVE=`（本阶段激活的单元号，逗号分隔）外还有
`DEACTIVE=`（本阶段退出工作的单元号），两者可同时出现在一行：

```text
*STAGE
1 ACTIVE=1,2,3
2 ACTIVE=4,5 DEACTIVE=1
```

`DEACTIVE` 对应支架拆除、合龙段置换、挂篮前移这类"构件退出"，
不是"加反向荷载"——被置为不激活的单元不参与刚度组装。

### 阶段支座增减：`*STAGE_BOUNDARY` / `*STAGE_UNBOUNDARY`

临时支墩、落架、支座体系转换通过两个 opt-in 段表达，阶段号对应 `*STAGE` 的
编号；`DOF` 可写单值或闭区间 `a-b`（普通节点 1~6，BEAM7 节点 1~7）：

```text
*STAGE_BOUNDARY
2 NODE=2 DOF=3 VALUE=-0.001
*STAGE_UNBOUNDARY
2 NODE=3 DOF=3
```

- 每个阶段都从基础 `*BOUNDARY` 重新开始：先移除本阶段 `*STAGE_UNBOUNDARY`
  指定的基础约束，再追加本阶段 `*STAGE_BOUNDARY` 的新增约束。
- `*STAGE_BOUNDARY` 只在**本阶段**有效，后续阶段不会自动继承；需要先解除
  临时支墩时，应把它写入基础 `*BOUNDARY`，再在落架阶段用
  `*STAGE_UNBOUNDARY` 解除（同一阶段可先解除再新增同一 `NODE/DOF` 来替换）。
- `VALUE` 是该阶段的指定位移（缺省 0）；`*STAGE_UNBOUNDARY` 不接受 `VALUE`。
- 校验：节点必须存在、DOF 不超节点自由度；同阶段无重复；`UNBOUNDARY` 必须
  命中基础约束；`BOUNDARY` 不得与未解除的基础约束重复。违例在 `readModel3D()`
  解析期报错。
- 3D 线性与非线性正装阶段均消费本约束；`finalStageModel3D()` 为活载影响线/
  模态/屈曲生成成桥构型时，使用最终阶段约束并把约束值归零，避免把施工阶段
  强制位移重复带入活载基准。3D 线性/非线性倒拆显式拒绝阶段支座变换。

### 阶段卸荷：`*STAGE_UNLOAD`

临时堆载、张拉设备反力等已施加节点荷载或单元分布荷载可在后续阶段撤销。3D
通过 opt-in 段 `*STAGE_UNLOAD` 表达，阶段号对应 `*STAGE` 编号；支持两种互斥写法：
`NODE=` + `DOF=`（`DOF` 单值或闭区间 `a-b`，普通节点 1~6，BEAM7 节点 1~7）或
`ELEM=`（单元号/区间/逗号列表）：

```text
*STAGE_LOAD
1 NODE=3 DOF=3 VALUE=-10000
*STAGE_ELEMENT_LOAD
1 ELEM=1,2 DIR=GZ Q1=-10000 Q2=-10000
*STAGE_UNLOAD
2 NODE=3 DOF=3
3 ELEM=1,2
```

- 每阶段先按 `(node,dof)` 移除此前各阶段累计的**全部** `*STAGE_LOAD`、按 `ELEM=`
  移除此前累计在该单元上的全部 `*STAGE_ELEMENT_LOAD`，再加入本阶段荷载；同一
  阶段可先卸旧载再加新载。
- 卸荷只作用于累计阶段节点/单元分布荷载，不改变阶段预应力等效荷载或支座约束。
- 节点卸荷在线性正装按“被卸除累计值的相反数”叠加卸载增量，非线性正装在
  累计 `loadSum` 中同步移除；阶段单元分布荷载及其 `ELEM=` 卸荷仅线性阶段支持，
  非线性正装与非线性倒拆显式拒绝。线性 `buildStageCumulative3D()` 的阶段累计
  荷载/单元分布荷载快照与 `finalStageBucklingModel3D()` 屈曲参考荷载同步扣除卸荷，
  因此 3D 线性倒拆可直接消费。
- 校验：阶段、节点、单元必须存在，DOF 不超节点自由度，同阶段不得重复卸荷；
  `ELEM=` 与 `NODE=/DOF=` 互斥，`NODE=`/`DOF=` 成对必填。未写该段时既有 `.dat`
  与默认数值路径逐位不变。

### 阶段单元分布荷载：`*STAGE_ELEMENT_LOAD`

施工阶段内作用在梁/杆单元上的分布荷载（如临时堆载、湿混凝土、铺装）用 opt-in
段 `*STAGE_ELEMENT_LOAD` 表达，语法与 2D 一致：

```text
*STAGE_ELEMENT_LOAD
1 ELEM=5-8 DIR=GZ Q1=-5000 Q2=-5000
```

- `<阶段号>` 必须指向已有 `*STAGE`；`ELEM=` 支持单号、区间与逗号列表；`DIR` 取
  `GX/GY/GZ`（全局轴）或 `LX/LY/LZ`（单元局部轴）；`Q1/Q2` 为单元 i/j 端线荷载
  强度（N/m），必须为有限数。
- 仅支持 `BEAM` / `TRUSS` / `CABLE` 单元；`BEAM7` 与离散单元显式拒绝。分布荷载
  引用的单元必须在本阶段已激活，否则求解期报错。
- 线性阶段：每阶段增量施加本阶段 `elemLoads`，由静态装配 `elementEquivalentLoad3D`
  转为一致节点荷载，BEAM 端部释放沿用释放凝聚；`*STAGE_UNLOAD ELEM=` 按被卸除
  累计分布荷载的相反数叠加。`buildStageCumulative3D()` 保存各阶段末累计分布荷载
  快照，线性倒拆可复现；`finalStageBucklingModel3D()` 的屈曲参考荷载同步累计/扣除。
- 非线性正装与非线性倒拆不支持阶段分布荷载（显式拒绝）；顶层 `*ELEMENT_LOAD` /
  `*GRAVITY` / `*SELF_WEIGHT` 在含施工阶段的模型中仍显式拒绝，请改用逐阶段
  `*STAGE_ELEMENT_LOAD`、`*STAGE_GRAVITY` / `*STAGE_SELF_WEIGHT` 或前处理折算为
  `*STAGE_LOAD` 节点荷载。
- 未写该段时既有 `.dat` 与结果路径逐位不变。

### 阶段重力与自重：`*STAGE_GRAVITY` / `*STAGE_SELF_WEIGHT`

施工阶段内按单元自动计算或显式施加自重（opt-in，3D 线性阶段内核原生）：

```text
*STAGE_GRAVITY
1 GX=0 GY=0 GZ=-9.81
*STAGE_SELF_WEIGHT
2 ELEM=ALL RULE=MASS VALUE=12000
3 ELEM=5-8 RULE=RHO VALUE=2500
```

- `*STAGE_GRAVITY <阶段号> GX=<gx> GY=<gy> GZ=<gz>`：重力加速度向量（m/s²），
  三列必填且必须有限；同一阶段只能定义一次。自声明阶段起生效并延续到后续阶段
  （后续阶段可再次声明覆盖，写全零可关闭自动计重）。
- `*STAGE_SELF_WEIGHT <阶段号> ELEM=<ALL|单元/区间/列表> RULE=<RHO|MASS> VALUE=<数值>`：
  本阶段**增量**显式自重。`RHO` 为密度 kg/m³（线荷载 `value·|g|·A`），`MASS` 为线
  质量 kg/m（`value·|g|`）；`ELEM=` 支持 `ALL` 或单号/区间/逗号列表；显式引用的
  单元必须存在、为 `BEAM`/`TRUSS`/`CABLE` 且在本阶段已激活；规则必须有本阶段或更早
  阶段的非零重力。未写重力就写自重、重复单元、非有限值或未知规则均在读入期报错。
- 自动密度自重：`(DENS·A+ADDMASS)·|g|`（与顶层 `*GRAVITY` 同式）对每个单元只在
  **首次处于有重力阶段**时计一次——重复声明同一重力或分阶段激活新单元不会重复计重；
  显式 `*STAGE_SELF_WEIGHT` 每次声明均按本阶段增量叠加（可与自动自重并存，用于二期铺装）。
  任意方向重力按单位向量施加；离散单元不参与静力自重，`BEAM7` 出现非零自重时显式拒绝。
- 线性正装由静态装配 `elementEquivalentLoad3D` 转一致节点荷载（含 BEAM 端部释放凝聚）；
  `buildStageCumulative3D()` 保存 `gravityLoadsAfter` 累计快照，线性倒拆可复现；
  `finalStageBucklingModel3D()` 屈曲参考荷载同步累计阶段重力/自重。阶段/成桥杆端内力回算
  使用同一批 `elemLoads`/`gravityLoads` 扣除固端力。
- 非线性正装与非线性倒拆对 `*STAGE_GRAVITY` / `*STAGE_SELF_WEIGHT` 显式拒绝（请使用
  线性阶段或折算为阶段节点荷载）。顶层 `*GRAVITY` / `*SELF_WEIGHT` 在含施工阶段模型中
  仍显式拒绝。未写这两段时既有 `.dat` 与数值路径逐位不变。

### 阶段均匀/逐单元温度：`*STAGE_TEMPERATURE` / `*STAGE_ELEMENT_TEMPERATURE`

施工阶段内的均匀温度变化与逐单元均匀/线性梯度温度（opt-in，3D 线性阶段）：

```text
*STAGE_TEMPERATURE
1 DT=15
*STAGE_ELEMENT_TEMPERATURE
2 ELEM=5-8 KIND=GRADIENT DT=10
```

- `*STAGE_TEMPERATURE <阶段号> DT=<dT ℃>`：本阶段**均匀温度增量**，作用于本阶段全部已激活单元；
  同一阶段只能定义一次，DT 必须为有限数。
- `*STAGE_ELEMENT_TEMPERATURE <阶段号> ELEM=<单元/区间/列表> KIND=<UNIFORM|GRADIENT> DT=<dT ℃>`：
  本阶段逐单元温度增量；`ELEM=` 必须显式给出（不支持 `ALL`，全单元均匀升温请用 `*STAGE_TEMPERATURE`）；
  `KIND` 取 `UNIFORM`（轴力 `E·A·α·ΔT`）或 `GRADIENT`（绕局部 y 弯曲 `E·Iy·α·ΔT/H`，仅 `BEAM` 且需梁高 `H`）；
  显式单元须存在、为 `BEAM`/`TRUSS`/`CABLE` 且在本阶段已激活；同一阶段可写多条，对同一单元累加。
- 语义与 `*STAGE_TEMP_PROFILE` 一致：均为**本阶段增量**，只施加到当前已激活单元，不跨阶段继承
  （后续阶段可写反向 `DT` 表达降温/卸载）；`ALPHA=0` 或 `DT=0` 时该单元不产生温度荷载。
- 线性正装经既有 `temperatureEquivalent3D` 转一致节点荷载（含 BEAM 端部释放凝聚）；`StageResult3D`
  保存本阶段 `uniformTemp`/`elemTemps`，成桥/阶段杆端内力回算时扣除热固端力；`compute3DStageEnvelope()`
  对非 BEAM 轴向单元同步扣 `α·ΔT` 热应变。线性倒拆与非线性正装/倒拆对阶段温度显式拒绝。
- 激活 `BEAM7` 出现非零均匀升温、或显式梯度指向非 BEAM 单元时显式拒绝。顶层 `*TEMPERATURE` /
  `*ELEMENT_TEMPERATURE` 在含施工阶段模型中仍显式拒绝。未写两段时既有 `.dat` 与数值路径逐位不变。

### 阶段调索：`TENSION=` / `L0=`

同一行里还可以同时给出本阶段的索张拉规格，都是"单元号:数值"的逗号列表：

```text
*STAGE
1 ACTIVE=1,2,3
2 ACTIVE=4,5 TENSION=12:3.2e6,13:3.1e6
3 TENSION=12:3.35e6,13:3.35e6,14:3.0e6
4 L0=15:10.234,16:10.301
```

- `TENSION=<单元>:<目标索力 N>`：**本阶段末**这根索必须正好是这么多力（正为
  张拉）。内核返回 6 轮修正的内部迭代（`solveModel3DStages(m, 6, 1e-4)`，相对
  容差 1e-4），收敛不了就停在最后一轮、把残差如实写进输出，不假装成功。
- `L0=<单元>:<无应力索长 m>`：直接给下料长度。此时期末索力是**算出来的结果**，
  不是目标值，内核也不会反过头去改 `L0`。

两者对同一单元**互斥**（同时给直接报错）。其余四条硬校验同样报错不静默：
指向非 `CABLE` 单元、指向本阶段未激活的单元、`TENSION<=0`（放张请用 `L0=`）、
`L0<=0`。

`TENSION=` 的语义是**力**，不是"再加多少力"。给过一次的索若在后续阶段不再写
`TENSION=`，它的索力仍是状态量、会随结构变形变化；末阶段输出的 `devDes` 就是
拿它跟"最近一次明确给定过的目标"比出来的漂移，用来量化"先张的索被后张的带跑
多少"。工程上应对办法是补一轮二次调索——实测可把 16 根索全部拉回目标。

**为什么线性内核也要做这套迭代**：`assembleStiffness3D` 把 `CABLE` 当桁架
（只按 `EA/L` 组装），**根本不读 `e.L0`**。所以"改索长"对线性结果毫无影响；
目标索力必须以一对沿索向的初应变等效节点荷载（`istrn += ΔP/(Eeff·A)`）进入
方程。`ΔP = N目标 − N当前`，按索力状态算，不能按"参考几何上的初张力"算：结构
变形 0.5 m 时后者与真实索力能差近一倍（实测把先张的索带到 +89%）。

`CE=<编号>:<数值>[,<编号>:<数值>...]`：**分级顶推（opt-in）**——覆盖该阶段
`*CE` 约束方程的常数项。`<编号>` 是 `*CE` 中约束的序号（从 1 起），`<数值>` 是
顶推量；`;` 也可作为多组之间的分隔符。线性阶段把数值当**本阶段增量 δ**，
非线性阶段由内核累加为**累计 Δ**（例：三阶段各写 `CE=1:0.01`，累计 0.01/0.02/0.03 m）。
本阶段不写 `CE=` 则不覆盖，沿用 `*CE` 原常数；引用不存在的 CE 编号直接报错。
见 `tests/benchmark/stage_ce_jack_3d/cases/stage_ce_jack.dat`。

**阶段是增量法**：每阶段解的是"本阶段荷载**增量**在当前构型上的响应"
（`mc.loads = st.loads`，不累计），成桥态 = Σ 各阶段增量——见
`compute3DFinalStageBeamForces`。索力则相反，是**状态量、不累加**。

**无 `*STAGE` 的静态回退**：`solveModel3DStages()` 在 `m.stages.empty()` 时调用
`solveModel3D()`，将静态解包装为 `stage=1`、`staticFallback=true` 的单阶段结果。
`example_3d_grillage` 的 `stage displacement envelope`、`beam force envelope`、
`final stage beam force/displacement` 与活载输出因此全部正常产出；杆端力回算保留顶层
`*ELEMENT_LOAD`/`*GRAVITY`/`*SELF_WEIGHT`/温度上下文，不能按阶段增量清零。该回退不改变
含 `*STAGE` 模型的增量法口径，也不会接受阶段模型中的顶层分布/重力/自重/温度荷载。

阶段求解输出（`example_3d_grillage.exe`）形如：

```text
STAGE2 E12 T=3.1997e+06 L0=10.2451 chord=10.3122 target=3.2000e+06 dev=1.1e-04 Tdes=3.2000e+06 devDes=1.1e-04
```

`T`/`L0`/`chord` 为阶段末状态，`target`/`dev` 只对本阶段明确调过的索非零，
`Tdes`/`devDes` 是相对设计目标的漂移。

### 阶段预应力：`PRESTRESS=`

施工阶段混凝土梁的纵向预应力，用**等效荷载法**，支持直线筋、二次抛物线
曲线筋，以及逐节点偏心 `PROFILE=` 的分段折线筋（可表达变高梁、梁节点上的
抛物线采样或任意折线束）：

```text
*STAGE
2 ACTIVE=1,2,3,4 PRESTRESS=1-4:1.5e7:-0.35:0.85
3 ACTIVE=5,6 PRESTRESS=5,6:1.5e7:-0.35:0.85
4 ACTIVE=7,8,9,10,11 PRESTRESS=7-11:P=1.5e7:E=-0.35:S=-0.15:LOSS=0.85
5 ACTIVE=12-16 PRESTRESS=12,13,14,15,16:P=1.5e7:PROFILE=0.10,0.02,-0.18,-0.24,-0.18:LOSS=0.85
```

三种写法（同一束只取其一，由值段是否含 `=` 自动判定）：

- **直线筋（位置模式）**：`PRESTRESS=<单元列表>:<P>:<e>[:<loss>]`
- **曲线筋（关键字模式）**：`PRESTRESS=<单元列表>:P=<P>:E=<e>:S=<矢高>[:LOSS=<loss>]`
- **逐节点偏心（关键字模式）**：
  `PRESTRESS=<单元列表>:P=<P>:PROFILE=<e0,e1,...>[:LOSS=<loss>|:LOSSREF=<编号>]`

字段：

- `<单元列表>`：连续梁单元的 id，`a-b` 范围或逗号列表。这些单元必须首尾相接
  成一条**开链**，链的首尾两端节点就是锚固端。
- `P`：张拉控制力 N（正）。
- `E` / `e`：**端部**偏心 m，**形心上方为正**（即 +z 方向）。下缘束写负值。
- `S` / `s`：**矢高** = 跨中偏心 − 端部偏心（m，向上为正）。`S=0` 即直线筋；
  `S<0` 跨中筋更低 → 产生向上均布力 → **上拱**。只在关键字模式出现。
- `PROFILE`：逐节点竖向偏心 `e0,e1,...`（m，**形心上方为正**），长度必须
  等于「单元数 + 1」，不允许空值、非有限值或重复单元；`PROFILE` 与 `E` / `S`
  互斥，且关键字模式仍必须有 `P=`。
- `LOSS` / `loss`：有效/张拉比，可省略（缺省 1.0），必须落在 `(0,1]`。
- `LOSSREF=<编号>`：引用 `*PRESTRESS_LOSS` 表按规范分项算损失，见下一节。
  **只在关键字模式可用，与 `LOSS` 必须且只能给一个**；位置模式不支持。

一束一个 `PRESTRESS=`，束号按本阶段内出现顺序自动编（1、2、…）。同一阶段可写
多束。`E/S` 曲线筋的抛物线定义在首尾锚固端连线上（矢高在弦中点），故
**要求链共线**；`PROFILE=` 是另一种显式线形，不要求梁链共线。

**`PROFILE=` 的链方向与等效荷载**：`ELEM` 必须按连续链顺序列出。多单元链
从首列出单元不与下一单元共用的自由端出发，沿列表逐单元走到末端；单单元链
没有第二条边可判方向，`PROFILE` 第 0 个值对应 `*EN` 的 `n1`、最后一个值对应
`n2`（BridgeStudio `TendonDef.prestress_profile_kwargs()` 会按此方向返回）。
每个 `e_k` 是**相对该梁节点形心的竖向偏心**，不是全局 z 坐标：
`z_tendon,k = z_beam_node,k + e_k`，`x/y` 跟随梁节点。

相邻梁节点之间的筋段按直线处理：设第 `k` 段端点
`p_k=(x_k,y_k,z_k+e_k)`、`p_{k+1}=(x_{k+1},y_{k+1},z_{k+1}+e_{k+1})`，
`u=(p_{k+1}-p_k)/|p_{k+1}-p_k|`，`r_k=(0,0,e_k)`，则第 `k` 段对混凝土施加：

- 节点 `k`：端点力 `+Pe·u`，节点力矩 `r_k × (+Pe·u)`；
- 节点 `k+1`：端点力 `-Pe·u`，节点力矩 `r_{k+1} × (-Pe·u)`。

中间节点累加前后两段的力和力矩。这样折点处自动形成合力与合力矩，任意非共线
梁链和变高梁都可按逐段折线精确施加；常量 `PROFILE` 在直梁链上退化为旧 `E=`
的轴压 + 两端偏心弯矩。对光滑抛物线，本口径是节点上的分段线性近似（不是
跨内二次精确积分），梁节点越密越接近真实曲线。`PROFILE` 只表达相对梁节点的
竖向偏心，不能另给独立横桥向偏位；若单元链在 `x-y` 平面折转，筋段跟随梁节点
折转。三维线性阶段与非线性正装阶段共用 `prestressProfileEquivalentLoads3D()`
同一公式；生命周期放张/重新激活、`STAGEEVOL=1` 的 `ΔPe` 也沿用该束的
`PROFILE` 等效荷载。

**阶段预应力生命周期（opt-in）**：`*STAGE` 行可写
`PRESTRESS_OFF=<张拉阶段>:<束号>,...` 或 `PRESTRESS_ON=<张拉阶段>:<束号>,...`，
在后续阶段放张或重新激活更早阶段张拉的阶段束（固定有效系数束或
`STAGEEVOL=1` 龄期演化束）：

```text
*STAGE
1 ACTIVE=1,2 PRESTRESS=1-2:P=1.0e6:E=-0.4:S=0.15:LOSS=0.9
2 PRESTRESS_OFF=1:1
3 PRESTRESS_ON=1:1
```

- 束号按张拉阶段内 `PRESTRESS=` 出现顺序从 1 编号；固定有效系数束放张/
  重新激活阶段施加与首次张拉相同等效荷载的 `-Pe` / `+Pe`（含曲线筋均布力
  节点化、锚固力与偏心弯矩，以及 `PROFILE` 逐节点分段荷载），并进入增量
  求解器；被引用束的梁链在放张/
  重新激活阶段必须仍处于激活状态。
- 只能引用更早阶段且存在的束；同一阶段不能同时放张和重新激活同一束；已放张
  不能再次放张，未放张不能重新激活；重复引用、非正编号均显式报错。
- `STAGEEVOL=1` 演化束保留首次张拉 `t0`：放张阶段先按本阶段 `TIME` 演化到
  理论 `Pe(t)`，再施加 `-Pe(t)` 卸除；放张期间继续更新理论龄期状态但不向
  结构追加预应力增量荷载；重新激活按同一 `t0` 演化到当前龄期的 `+Pe(t)`
  恢复，不重新开启损失时钟。`stage prestress state` / `[PRESTRESSSTATE]`
  在放张行末追加 `ACTIVE=0`（缺省 `ACTIVE=1`），理论龄期状态仍保留。
- 三维线性正装与非线性正装均支持：线性增量求解按当前激活构型施加 ±Pe
  等效荷载；非线性全量平衡在 `psKeep` 中保留累计等效荷载，放张追加
  `-Pe`、重新激活再追加 `+Pe`。三维线性/非线性倒拆仍显式拒绝生命周期，
  避免忽略倒拆方向。
- 默认不写 `PRESTRESS_OFF/PRESTRESS_ON` 时既有路径、结果与黄金哈希逐位不变；
  该特性不改变 `stage prestress force` 段“只记张拉阶段新束”的既有口径，
  最终累计成桥内力体现放张/重新激活后的状态。

**等效荷载**：直线筋只有三样——两端一对轴压 `Pe`（沿梁轴，压短梁）+ 两端一对
偏心弯矩 `Pe·e`（绕横轴）。曲线筋在这三样之外再叠加两样，且必须同时施加才能
静力自平衡（竖向合力 = 0）：两端锚固切线竖向力 `4Pe·S/L`（两端同向，指束凹侧）
+ 跨内竖向均布 `q = −8Pe·S/L²` 节点化（首尾各半跨、中间节点全跨）。这里
`Pe = P·loss`。

**直线筋不产生上拱**——它只给轴压和端部弯矩，跨内无反弯；悬臂梁下缘直线束的
端部弯矩使自由端**下挠**（不是上拱），见 `test_3d.cpp` [25]。上拱来自**曲线筋**
（`S≠0`）的跨内反向均布力，且**依赖跨内单元细分**：本内核单元内弯矩仍是线性，
束跨内越细越接近抛物线的二次弯矩（单单元束的 `S` 效应会被两端抵消、退化为直线
筋）。见 `test_3d.cpp` [26] 的闭式解 `上拱 = −Pe·S·L²/(12EI)`。

硬校验（报错不静默）：`P<=0`、`loss` 不在 `(0,1]`、单元列表非空、指向非
`BEAM/BEAM7` 单元、指向本阶段未激活单元、单元不构成一条开链、曲线筋（`S≠0`）
链不共线；`PROFILE` 还要求与 `E/S` 互斥、点数 = 单元数 + 1、全部有限、
ELEM 不重复/不闭环、按链序给出且相邻节点不重合。

与调索一样走**增量法**：等效荷载只在本阶段施加一次，产生的变形与内力通过累计
位移跨阶段延续；预加力是**状态量、不累加**。直线筋的轴向方向取锚固端连线的
单位向量，故无 `PROFILE` 的旧直线筋在非共线梁链上仍按首尾连线近似轴向；
`E/S` 曲线筋链不共线直接报错；`PROFILE` 不做首尾弦近似，而是按每个相邻节点
间的直线筋段分别施加端点力与偏心矩。

阶段求解输出（`example_3d_grillage.exe`）形如：

```text
STAGE2 P1 Pe=1.275e+07
```

`Pe` 为有效预加力（= `P·loss`），只在张拉那一阶段出现，不累加。

### B-6 内核主线：阶段预应力高级验算键（全部 opt-in，默认关）

以下键都写在 `*STAGE` 行上，**不开时既有 `.dat`、数值、结果与黄金哈希
逐位不变**；缺输入时中文显式拒绝，不补零、不冒充校核完成。BridgeStudio
侧解析/互核/血缘见《评审建议落实对照表.md》B-6 行。

**`SECONDARY=1` 主次弯矩分离**：内核对每个阶段真跑「仅本阶段预应力等效
荷载」工况回算 M_r，summary 输出 `stage prestress secondary` 段，逐梁端
给 M_1=Σ(−Pe·e_pn)、M_p2=M_r−M_1（JTG 3362-2018 §6.1.6 口径）；Mr 不含
外荷载与累计效应。与 `COUPLE=1` 的水平偏心（`EY=`/`EYPROFILE=`）互斥，
组合显式拒绝。

**`COUPLE=1` 组合截面协同刚度**：要求阶段束给出 `AP=`（m²）与 `EP=`
（Pa，成对校验）；把本阶段活跃束按平行轴并入 EA/EIy：
`EA=Eeff·A+ΣEp·Ap`、`EIy=Eeff·Iy+ΣEp·Ap·⟨e_z²⟩`（⟨·⟩ 为沿单元精确积分
均值）。再给 `EY=`（常量竖向偏心）或 `EYPROFILE=`（逐节点，同 PROFILE
语法）时进一步并入 `EIz=Eeff·Iz+ΣEp·Ap·⟨e_y²⟩`、
`GJ=θ·G·J+ΣEp·Ap·⟨e_y²+e_z²⟩`，summary 的 `stage section stiffness`
段追加 EIZ/GJC 等水平列；混凝土 E/G 按 Eeff(t) 同步折减。只折减钢束组合
刚度，不虚构普通钢筋项。

**`BOND=1` 粘结滑移—开裂耦合**：在 `COUPLE=1` 基础上给
`BONDL=`（锚固长度 m）、`BONDS0=`/`BONDSU=`（双线性拐点 m，要求
`0 < BONDS0 < BONDSU`）。按 8×4 Gauss 等效矩形纤维统计受拉开裂面积比
ρcr，平均滑移 `s = Lb·ρcr·(σp/Ep)`，传递效率 η 三段式（1 / (su−s)/(su−s0)
/ 0），阻尼固定点迭代收敛后折减钢束组合刚度；summary 输出
`stage bond slip` 段（ρcr/滑移/η/迭代数/收敛标志逐行）。唯象平均滑移
折减，不含钢筋屈服与 3D 实体粘结单元。

**`CRACKHIST=1` 累计裂缝历史**：在 `BOND=1` 且**非首阶段**时开启——受拉
开裂在施工阶段时间尺度上不可逆，跨阶段按单元取即时 ρcr 的累计包络，
后续阶段消费包络计算滑移与 η；`stage bond slip` 段仅 CRACKHIST 行追加
`RHOHIST=` 列。默认输出（无 CRACKHIST 行）逐字节不变。循环荷载退化
（疲劳 S-N）无输入数据源，仍不在列。

### 阶段预应力分项损失：`*PRESTRESS_LOSS` + `LOSSREF=`

3D 与 2D **共用** `prestress_loss.hpp` 的公式与键名（JTG 3362-2018 §6.2）。
先声明一张参数表，再在束上引用；同一张表可被多束复用：

```text
*PRESTRESS_LOSS
1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 MU=0.25 K=0.0015 THETA=0.2 X=10 DELTA_L=0.006 L=10 T1=15 T2=35 SIGMA_PC4=8e6 SIGMA_PC6=8e6 PSI=1.0 ZETA=0.3 ECS=2e-4 PHI=2.0 RHO=0.005 RHOPS=1.0 POST=1

*STAGE
1 ACTIVE=1-4 PRESTRESS=1-4:P=15000000:E=-0.35:LOSSREF=1
```

- 表行格式 `<编号> KEY=VALUE …`，键名、单位与 2D `input_format.md` §6.4 完全一致；
  `REBAR=1` 切预应力螺纹钢筋的 σl5 口径，`POST=0` 切先张法。
- 内核**读完整份文件后**才解析引用，所以表写在 `*STAGE` 之前或之后都行。
  引用不存在的编号、`σpe/σcon` 不在 `(0,1]`、或未经 `readModel3D` 解析就直接
  求解，都明确报错；不会静默退回 `loss=1.0`。
- `σpe` 按张拉方式取 `σcon−σl1−σl2−σl4`（后张）或 `σcon−σl2`（先张）。
  **σl3 / σl5 / σl6 是后期损失，不进 σpe，也不进有效预加力。**
  有效比 `loss = σpe/σcon`，等效荷载仍用 `Pe = P·loss`。
  opt-in `FINAL=1` 时（默认 `FINAL=0` 逐位不变），`σpe` 再扣除
  σl3/σl5/σl6，`RATIO=最终σpe/σcon`，等效荷载 `Pe=P·RATIO` 使用最终有效比；
  若扣后 `σpe≤0` 显式报错。`FINAL` 与 `C2D`/`C_SKIP` 可组合：前者只决定
  是否把已算出的后期损失计入有效应力。
  显式 `STAGEEVOL=1`（与 `FINAL=1`、`C2D=1` 同用）时，3D 阶段束按阶段
  `TIME` 演化 σl6：首次张拉阶段以本阶段 `TIME=t0` 计入即时损失（σl6=0），
  后续阶段以当前 `TIME=t` 调用同一 `computePrestressLossesAtAge()` 重算
  最终有效比，并施加 `ΔPe=P·(ratio_new−ratio_old)` 的增量等效荷载。线性
  `solveModel3DStages()` 把 ΔPe 作为本阶段增量荷载累加到累计位移；非线性
  `solveModel3DStagesNonlinear()` 把 ΔPe 留在全量平衡的 `psKeep` 中，使
  总预加力始终等于当前 `Pe(t)`。要求所有阶段 `TIME>0`、有限且按阶段号不
  倒退，`C_SKIP=0`；不满足或损失表缺 `FINAL=1`/`C2D=1` 均显式报错。默认
  `STAGEEVOL=0` 不写键，旧路径与数值逐位不变。`STAGEEVOL=1` 可与
  `PRESTRESS_OFF/PRESTRESS_ON` 同用：放张时保留首次张拉 `t0`，先按当前
  `TIME` 演化到 `Pe(t)` 再施加 `-Pe(t)`，放张期间继续更新理论龄期状态但
  不施加结构增量；重新激活按当前龄期 `+Pe(t)` 恢复，不重开损失时钟。
- 只有 `LOSSREF` 路径才在结果里多写一段（12 位有效数字）：

```text
stage prestress loss
STAGE1 P1 SIGMA_CON=1395000000 SL1=87790888.5885 SL2=117000000 SL3=40000000 SL4=45217391.3043 SL5=20645991.0476 SL6=108364004.044 SPE=1144991720.11 RATIO=0.820782595059
```

  启用 `L2ANTI=1` 且存在管道摩擦时，同一行末尾按 2D `[PRESTRESSLOSS2D]`
  同源格式追加四个中间量（仍为 12 位有效数字）：

```text
stage prestress loss
STAGE1 P1 SIGMA_CON=1395000000 SL1=87790888.5885 SL2=87965271.1028 SL3=40000000 SL4=45217391.3043 SL5=24028487.5486 SL6=108364004.044 SPE=1174026449 RATIO=0.841596020792 LF=5.00993169776 DSL2D=8779088.85885 DSL2PEAK=87965271.1028 BRANCH=1
```

  `LF` 是反向摩擦影响长度（m），`DSL2D=σl1(l)/l`（Pa/m），
  `DSL2PEAK` 是张拉端 `x=0` 的 σl2 峰值（Pa），
  `BRANCH=1` 为 `lf≤l`、`2` 为 `lf>l`；`L2ANTI=0` 或无摩擦退化时
  （`BRANCH=0`）不追加，旧行字段与顺序逐位不变。段内**不写束长 L**，
  BridgeStudio 只从模型表取 L 展开 σl2(x) 设计辅助表，不反算、不重算，
  也不把沿程表接回 `σpe` / `Pe`。
  `stage prestress force` 段保持原来的 6 位有效数字、逐位不变。只给 `LOSS=`
  的束**不产生**这个段——内核没算过分项，就不拿一堆 0 冒充「各项损失为 0」。
- 启用 `STAGEEVOL=1` 时，`<stem>_summary.txt` 另写 `stage prestress state`
  段（仅在存在演化状态行时出现，默认模型逐字节不变）；每行给出当前阶段、
  稳定束键 `T<t0阶段> P<id>`、`SIGMA_CON/T0/T/P/LOSS/PE/SPE/SL6`，使后续
  阶段每束的实际 `Pe(t)` 可逐阶段审计，而不是只靠成桥轴力反推。线性
  `StageResult3D::prestressStates` 与非线性 `NLStageResult3D::prestressStates`
  同源；`example_3d_stage_nl` 在 `[PRESTRESSSTATE]` 子段输出同一行格式。
  生命周期放张期间行末追加可选 `ACTIVE=0`（缺省视为 `1`）；此时
  `LOSS/PE/SPE/SL6` 仍是按当前 `TIME` 算出的理论龄期状态，只表示该阶段
  不向结构施加预应力增量荷载。
- 边界与 2D 相同：σl2 默认按直线筋 `ΣΔl/l·Ep`；opt-in `L2ANTI=1` 按附录 G
  反摩擦，代表截面仍只取张拉端 `x=0`，`L2REPX≠0` 显式拒绝；
  `εcs` / `φ` 需按附录 C 查表输入，程序不按龄期自动发展；分项损失不含
  筋-混凝土协同、次内力与截面应力验算。

## 三维影响线

```text
*INFLUENCE_3D
2 2
```

## 三维车道荷载

```text
*LANE_3D
NODES=1,2,3 Q=-10.0 P=-100.0 DOF=2 IMPACT=1.15 REDUCTION=0.9
```

`CODE=JTG_D60` 可按跨径自动生成车道荷载：`Q=10.5 kN/m`、`P=Pk(L)`
（L 取车道首末节点距离），无需手工填 `Q`/`P`。

```text
*LANE_3D
NODES=1,2,3 DOF=2 CODE=JTG_D60
```

横向布载（多车道）：单梁模型横向只有一个节点，算不出严格横向影响面，
规范上用**横向分布系数法**把多车道并排布载 + 偏载放大折进纵向影响线包络。
乘子 `m = LANE_COUNT · REDUCTION · ECCENTRICITY`：

```text
*LANE_3D
NODES=... CODE=JTG_D60 LANE_COUNT=3 REDUCTION=0.78 ECCENTRICITY=1.15
```

- `LANE_COUNT`：横向设计车道数（缺省 1）。
- `REDUCTION`：多车道横向折减系数（JTG D60-2015 表 4.3.1-5；3 道取 0.78）。
- `ECCENTRICITY`：偏载增大系数（横向偏载对纵向内力的放大，经验值，缺省 1.0）。

三个量都缺省时退化为单车道近似（旧的 `impact·reduction` 乘子）。

汽车冲击（JTG D60）：`IMPACT` 是**放大倍数**（`1+μ`），不是纯冲击系数 μ。索承
体系（`*CABLE_BRIDGE`/`*CABLE`）下，若 `IMPACT` 缺省（=1.0），`cable_solver`
自动在**成桥态切线刚度**上求竖向一阶弯曲基频 f1（识别主梁竖向位移 w 主导的
最低阶），按 JTG D60 算 μ（f<1.5→0.05，1.5~14→0.1767·ln f−0.0157，>14→0.45）
并乘 `1+μ`；显式写非 1.0 的 `IMPACT` 则尊重手动值。基频须用成桥态切线刚度
（张紧索切线刚度远大于弹性刚度），线弹性装配会把基频算低、μ 失真。meta 输出
`f1_vertical`/`impact_mu`/`impact_factor`。

**端部释放模型的冲击口径**：`IMPACT` 缺省或显式写 `1.0` 都表示“由模态基频
自动求冲击”。释放模型的模态/屈曲已通过释放凝聚支持，因此可自动按释放后
竖向弯曲基频求 `1+μ`，也可显式给不等于 1.0 的 `IMPACT` 覆盖；两种方式下
活载内力包络与完整状态影响线均正常运行，释放端对应内力保持 0。若释放模型
模态计算失败（例如全部单元无质量）或未能得到有效基频，自动冲击会直接报错，
不静默按 1.0 计算。

## 三维影响面

```text
*LANE_SURFACE_3D
X_NODES=1,2,3 Y_NODES=1,2 Q=-10.0 P=-100.0 DOF=2 LANE_COUNT=2 IMPACT=1.15
```

`*LANE_SURFACE_3D` 同样支持 `CODE=JTG_D60`，并按 `LANE_COUNT` 自动横向折减。

## 三维单元影响线

按**单元**取影响系数（求某根杆的内力影响面时用），与按节点自由度的
`*INFLUENCE_3D` 并列：

```text
*ELEMENT_INFLUENCE_3D
37
41
```

每行一个单元号；也可一行写多个。

## 索承体系成桥态（斜拉桥 / 悬索桥）

以下五段**只由 `cable_solver.exe` 读取**。`example_3d_grillage.exe` 不认识
这些段——它只做线弹性的梁格求解。两种桥型共用同一个 exe，靠"有没有
`*SUSP_BRIDGE` 段"区分：有就是悬索桥，没有而给了 `*CABLE_BRIDGE`/`*CABLE`
就是斜拉桥。

### 斜拉桥：`*CABLE_BRIDGE` + `*CABLE`

```text
*CABLE_BRIDGE
MODE=COMPLETION NLSTEPS=3 NEWTON=30 MAXITER=20 TOL=1e-8 TOLT=1e-7 METHOD=MINENERGY MINT=0.02 VERBOSE=0

*CABLE
101 7           4000000.0
102 7           4000000.0
```

`*CABLE` 每行一根索：`<索单元号> <梁侧锚点节点号> [目标索力 N]`。
索力缺省或为 0 表示"自动定"（按 `METHOD` 定）。整段省略则自动取模型里
全部 `CABLE` 单元，锚点取 z 较低的那一端。

| 键 | 默认 | 含义 |
|---|---|---|
| `MODE` | `COMPLETION` | `COMPLETION` 成桥态闭环 / `TENSION` 定索力找形 / `STATIC` 纯静力 |
| `NLSTEPS` | `3` | 非线性荷载步数 |
| `NEWTON` | `30` | 每个荷载步的 Newton 迭代上限 |
| `MAXITER` | `20` | 外层迭代（索长 / 几何闭合）上限 |
| `MAXLENITER` | `15` | 索长迭代上限（悬索桥路径用） |
| `TOL` | `1e-8` | 几何闭合容差（m） |
| `TOLT` | `1e-7` | 索力相对容差 |
| `METHOD` | `MINENERGY` | 自动定索力方法；给 `RIGID` 则用刚性支承连续梁法 |
| `MINT` | `0.02` | 保力下限 = 该比例 × 最大索力 |
| `MINABS` | `0.0` | 保力下限的绝对值（N），给定后优先于 `MINT` |
| `DECKLOAD` | `0.0` | 桥面恒载合计（N），仅用于校核报告；0 = 未知 |
| `SENSITIVITY` | `LOWRANK` | 仅 `COMPLETION`：几何闭合敏感度 `LOWRANK`（默认，低秩 Woodbury）/ `FULL`（P3-3b 完整形状敏感度 `K_shape`，二次收敛但更贵）/ `FIXEDPOINT`（纯不动点，仅供对照）。未知值报错，不静默回退 |
| `LIVE_STATE` | `0` | `1` = 成桥态一致切线刚度下输出逐车道×逐梁端 N/My/Vz 活载影响线（`[GIRDER_LIVE_STATE]` 段，B-7b opt-in）；只接受 0/1 |
| `VERBOSE` | `0` | 非 0 打印迭代细节；`FULL` 下另打印 `nt`、`|K_shape|max`、`|G_full|max`、`σ(I+G)` 与条件数 |

`SENSITIVITY` 是内核级诊断开关，BridgeStudio 的 `.dat` 导出不写它，
缺省即走既有路径，成桥态结果与之前逐位一致。三条路径只换 Newton 的
敏感度矩阵 `G`，线搜索与不动点兜底相同；口径与实测对比见
`USER_MANUAL.md §9.8`。

### 悬索桥：`*SUSP_BRIDGE` + `*MAINCABLE` + `*HANGER`

```text
*SUSP_BRIDGE
SYSTEM=EARTH TOWER1=3007 TOWER2=4007 SAG=30.0 DECKE0=1001 DECKE1=1060

*MAINCABLE
3001 3002 3003 ... 3040

*HANGER
2001 2002 2003 ... 2028
```

| 键 | 含义 |
|---|---|
| `SYSTEM` | `EARTH` 地锚式 / `SELF` 自锚式（其余取值按地锚式处理） |
| `TOWER1` `TOWER2` | 主缆链上的**塔顶节点号**，必须按桥纵向先后给出 |
| `SAG` | 主跨矢高（m），>0 时优先于 `SAGRATIO` |
| `SAGRATIO` | 矢跨比（`0.1` 表示 1/10）；两者都不给则报错 |
| `DECKE0` `DECKE1` | 加劲梁单元号区间，只影响 `[GIRDER]` 段的输出范围 |

协作体系（斜拉-悬索）在 `*CABLE_BRIDGE` 段用 `SYSTEM=COOP` 开启：

```text
*CABLE_BRIDGE
MODE=COMPLETION
SYSTEM=COOP
...
*SUSP_BRIDGE
SYSTEM=EARTH TOWER1=... TOWER2=... SAG=... DECKE0=... DECKE1=...
*MAINCABLE
...（主缆链，按锚→塔1→塔2→锚）
*HANGER
...（吊索）
*CABLE
<斜拉索单元号> <锚点节点号> <目标索力 N>   ← 每根必须给正目标索力
```

- `SYSTEM=COOP` 只属于 `*CABLE_BRIDGE`，表示"斜拉+悬索协作"；`*SUSP_BRIDGE`
  的 `SYSTEM=EARTH/SELF` 仍表示锚固类型，两者互不覆盖。缺省（不写
  `SYSTEM=COOP`）走既有纯斜拉/纯悬索路径，输出逐位不变。
- 斜拉索单元号不得同时出现在 `*MAINCABLE` / `*HANGER`（含 `_n` 附加平面）
  里，否则报"协作体系编号冲突"；每根 `*CABLE` 必须给正目标索力，否则报
  "必须给目标索力"。两类错误都显式退出，不静默计算。
- 悬索找形只覆盖主缆/吊索的目标索力，`*CABLE` 里的斜拉索目标索力**保留**
  并一起进入既有索长闭环；因此不必另造联合迭代。
- 结果文件在 `[END]` 前追加 `[COOPERATIVE]` 段（见下），报告四类残差
  `r_main` / `r_stay` / `r_girder` / `r_tower` 与总判定 `coop_ok`。
- 该开关为内核 opt-in，BridgeStudio 前处理默认不写；几何/力学口径与阶段二
  建造器能力见 `BridgeStudio/组合体系接入规格.md`。

`*MAINCABLE` 的单元必须**严格按"锚 → 塔1 → 塔2 → 锚"的链序**排列，内核
按这个顺序积分索多边形；顺序错了，找形出来的 H 与线形都是错的。
`*HANGER` 每根吊索必须一端接主缆、一端接加劲梁。

#### 双主缆 / 多索面（opt-in）

第二索面用带 `_n`（`n≥2`）后缀的段登记，无后缀段永远是 plane 1：

```text
*SUSP_BRIDGE
SYSTEM=EARTH TOWER1=... TOWER2=... SAG=... DECKE0=... DECKE1=...
*MAINCABLE
301 302 ... 400          ← 第一索面主缆链（单链语义）
*HANGER
201 202 ... 280
*SUSP_BRIDGE_PLANE_2
TOWER1=... TOWER2=...    ← 第二索面塔顶节点
*MAINCABLE_2
701 702 ... 800          ← 第二索面主缆链，同样严格按链序
*HANGER_2
601 602 ... 680
```

- 每个索面**各自找形**：各自的 H、索多边形与吊索映射，结果合并进同一份
  `[CABLE]` / `[MAINCABLE]` / `[HANGER]` 输出。
- 结果头部**仅在多平面时**追加 `susp_plane_count=` 与 `plane_n_H_kN=`；
  单平面的既有行顺序与取值逐字节不变。
- 实现约束：附加平面的索**不并入** `cfg.mainCable` / `cfg.hangers`。
  下游施工阶段 `findErectionState`、主缆段校核与 `[MAINCABLE]` 输出都把
  它们当作**一条连续链**；混入第二平面会在两链接缝处误报"不连续"。
  全部平面的索力只在 `cfg.cables` 中登记。
- `*SUSP_BRIDGE_PLANE_n` 只需要 `TOWER1` / `TOWER2`；`SYSTEM` / `SAG` /
  `DECKE0` / `DECKE1` 仍由 plane 1 段给出，各索面共用。

**两条硬校验**（违反直接报错退出，不静默计算）：

1. `TOWER1` / `TOWER2` 指到的节点上必须有梁单元。主缆若在塔顶旁边另建
   一个坐标重合的节点，主缆就成了"锚到锚的自由索"，塔不参与受力；这种
   错误求解照样收敛、位移倾角都正常，只有索力掉到设计值的百分之一。
2. 主缆两个端节点必须"要么被约束（锚碇）、要么接加劲梁（自锚式）"，
   否则是悬空索。

**两种体系的差别全在边界条件里**，内核不做特殊处理：

- 地锚式：主缆端锚在锚碇（节点全约束），H 传给地基；加劲梁端纵向固定；
  梁内轴力 ≈ 0。
- 自锚式：主缆端锚在加劲梁端节点上，H 压进加劲梁（梁内轴力 ≈ −H）；
  梁端纵向必须自由，纵向约束放跨中。

自锚式还有一条几何约束：锚点处主缆竖向分力 `V = H·Δz/L − qL/2`，令
`V = 0` 得平衡边跨 `L = √(2HΔz/q)`。边跨短于这个值，主缆在锚点就仍有
向上的分力，梁端会被拔起来（梁端支座不能承拉）。这不是偏好，是几何要求。

### 输出

与 `.dat` 同目录写 `<stem>_cable.txt`，分段纯文本，按段名顺序解析：

```text
mode=... nodes=... elements=... cables=... dofs=...
converged=... iterations=... elapsed_ms=...
closure_err=... tension_err=...
support_v_sum_kN=... applied_v_kN=... balance_pct=...
[CABLE]    elem anchor T L0 chord Ltarget dL dz
[MAINCABLE] elem T L0 z chordEnd
[HANGER]   elem deckNode T L0 chord
[GIRDER]   elem N My Vz
[GIRDEREND] elem end N My Vz
[GIRDER_LIVE] elem end NMin NMax MyMin MyMax VzMin VzMax
[REACTION] node dof R
[CAMBER]   node dx dy dz
[ERECTED]  node x y z
[U]        node dof value
[MODAL]    NMODES/NDOF/MASS/F/S ...（成桥态一致切线刚度上的模态，见 modal_output_3d.hpp）
[BUCKLING] ERROR=nonlinear_state_not_supported（本内核不做线弹性屈曲，见 buckling_output_3d.hpp）
[STABILITY] KIND/STATUS/BASIS/NSTEP/.../I（STABILITY=1 opt-in 球面弧长法平衡路径，见下）
[LENGTH]   KIND/STATUS/ERRKIND/.../I/E/NJ/J（外层索长迭代 / 几何闭合逐轮过程，见下）
[NEWTON]   KIND/STATUS/STAGE/NSTEP/.../S（内层共转列式 Newton 逐迭代过程，见下）
[OPT]      KIND/STATUS/OBJECTIVE/.../I/T（带约束成桥目标索力优化，见下）
[COOPERATIVE] 仅 SYSTEM=COOP 写：coop_system/susp_segments/stay_cables/susp_planes、
             coop_susp_share_pct/coop_stay_share_pct/coop_joint_gradient、
             coop_tower_H_main_kN/coop_tower_H_side_kN/coop_tower_H_residual_kN、
             r_main/r_stay/r_girder/r_tower/coop_ok
[END]
```

`[COOPERATIVE]` 只在协作模式出现；非协作结果文件不含本段，既有段行序与
取值逐位不变。段头必须登记进 `BridgeStudio/fem_eigen_3d.py::sections`，
否则四类残差行会被上一段的正则收走、污染旧段。

`[GIRDER]` **只有悬索桥有**，每根加劲梁一行，`N`/`My`/`Vz` **各自**取两端中
绝对值较大者。它是给曲线和摘要看的——`max|N|` 可能来自 i 端、`max|My|` 来自
j 端，这一行描述的是梁上并不存在的截面，**不能拿它算应力**。

`[GIRDEREND]` 两种桥型都有，**每一端一行**（`end=1` 为 i 端、`2` 为 j 端），
所有 `BEAM`/`BEAM7` 单元都列。应力 `σ = N/A ± My/W` 必须用这一段：只有同一
端才是同一截面。主梁与塔柱都在里面——内核不替使用者判断"哪根是主梁"，
那个判断由前处理按 (材料, 实常数) 分组做。

内力是对着**制造线形**（`[ERECTED]`）算的：位移 `u` 是相对制造线形的量，
若拿设计构形当参考，算出来的梁内力会把预拱度当成变形。

### 索长迭代 / 制造线形几何闭合过程量（`[LENGTH]`）

段格式与口径定义在 `cable_length_output_3d.hpp`。它是**把内核已经算出来的
`IterationTrace3D` 写出来**，不改任何数值口径、不改变收敛判据：

```text
[LENGTH]
KIND=cable_length STATUS=ok ERRKIND=tension_rel
NCABLES=48 NITER=6 MAXITER=15 TOL=1e-07 CONVERGED=1
SENS JAVAIL=1 JREBUILD=1 JDIAGMIN=-3.05e7 JDIAGMAX=-9.6e6
I 1 0.6239684236 0.05139830483 0.1564928983 0.001698811455 1 0 REBUILD
I 2 0.007025579264 0.1572006999 0.0008461001838 9.169278796e-06 1 0 -
I 3 3.069754663e-08 0.1574791316 0 0 1 0 CONVERGED
E 9001 682510.3021 682510.3027 36.39508919 36.41630034 36.40054945
NJ=48
J 0 0 -30544922.38
J 0 1 1791540.618
```

- `KIND=cable_length`（`MODE=TENSION`）：未知量是各索无应力长度 L0，
  `ERRKIND=tension_rel` 的控制误差是 **max 相对索力偏差**（无量纲），
  由影响矩阵 `J = ∂T_i/∂L0_j = M·D` 的 Newton 步命中；`JAVAIL=1` 时
  给完整 `NJ` + `J <i> <j> <value>`（0 起）。`J` 对角应为负——放长 L0
  索力下降。冻结复用、残差停滞才重建，`JREBUILD` 记次数。
- `KIND=erection_geometry`（`MODE=COMPLETION`）：未知量是节点坐标偏移
  ΔX（制造线形预抬高），`ERRKIND=closure_m` 的控制误差是
  `max|ΔX + u|`（**单位 m**），走低秩 Newton / Woodbury + 回溯线搜索 +
  不动点兜底；**不产出 J**（`JAVAIL=0`），`SENS` 只给敏感度算子对角范围。
- `I` 行：`<it> <err> <geomErr> <stepMax> <stepRelMax> <alpha>
  <lineSearch> <flags>`；`geomErr = max|成桥弦长 − 设计弦长|`（m）只是
  **结果量、不作收敛判据**；`flags` 是 `REBUILD/CAPPED/FALLBACK/CONVERGED`
  的逗号串，无事件写 `-`。
- `E` 行：`<elem> <Ttarget_N> <Tfinal_N> <L0_m> <chord_m> <Ltar_m>`，
  力单位 **N**（前端换算成 kN）。
- `MODE=STATIC` 与悬索桥找形是闭式反算 L0 后一次求解，本来就没有外层
  迭代，写 `KIND=none STATUS=not_applicable` +
  `ERROR=no_iteration_static_mode` / `no_iteration_suspension_formfinding`。
  **不静默**：下游不给空表、不把它当求解失败。

**两条最容易读错的口径**：① 两种迭代的控制误差单位不同、判据不同，
不能画在同一根轴上；② 索力命中 ≠ 线形闭合——TENSION 实测索力收敛到
~3e-8 而成桥弦长偏差稳定在 0.15 m 左右，制造线形必须另跑 COMPLETION。
过程量只说明数值如何收敛，**不是规范意义上的设计合格判定**；未收敛如实
写 `STATUS=not_converged`。

### 内层共转列式 Newton 过程量（`[NEWTON]`）

段格式与口径定义在 `newton_output_3d.hpp`。它写的是
`solveModel3DNonlinear` 已经算出的 `NewtonTrace3D`，**不改任何数值口径**。
与 `[LENGTH]` 是两层不同的迭代：外层改模型参数（L0 或制造线形 ΔX），
每轮重跑一次完整非线性平衡；内层在给定模型上做荷载步 + Newton 求位移。
成桥态只写**收敛那一轮**的内层过程；`example_3d_stage_nl` 写出的
`<stem>.nlstage.txt` 则在每个 `STAGE` 块里各写一段（多一行 `STAGE=<id>`）。

```text
[NEWTON]
KIND=newton_cr STATUS=ok
NSTEP=3 NITER=15 MAXITER=30 TOLF=1e-08 TOLD=1e-09 CONVERGED=1
       REFACT=1 RESFIRST=19024291.18 RESLAST=0.04180729204
S 1 1 0.3333333333 19024291.18 0.4578740125 3059597.38 1 0
S 1 2 0.3333333333 4900282.175 0.1468978793 3059597.38 0 0
...
S 3 4 1 0.04180729204 6.325719466e-09 9178792.139 0 1
```

- `S <loadStep> <iter> <lambda> <|R|> <|du|> <|Ftarget|> <refactor> <converged>`：
  `iter` 是**该荷载步内**的迭代序号；`lambda = loadStep/NSTEP`；
  `|R|`/`|du|`/`|Ftarget|` 只统计自由自由度；末两列是 0|1，
  `converged=1` 表示该步之后 break。
- 收敛判据是 **或**：`|R| ≤ TOLF·max(|Ftarget|,1e-12)` 或
  `|du| ≤ TOLD·max(1,|u|)`，**每个荷载步都要满足**。换荷载步时
  `|Ftarget|` 变大，残差会跳升——整条 `|R|` 曲线不是单调的，不能按
  "跨步单调下降"去读，更不能据此判定发散。
- `REFACT` 只统计符号分解重建（首次 / 稀疏模式单调增长时新增位置），
  数值 `refactorize` 不计；是性能诊断量，不是力学量。
- 无内层过程（旧内核 / 未走几何非线性平衡）写
  `KIND=none STATUS=not_applicable` + `ERROR=no_newton_solution`，不摆空段。

过程量只说明"数值怎么收敛"，规范没有 Newton 迭代轮数的合格限值。

### 非线性稳定全过程（`[STABILITY]`，`STABILITY=1` opt-in）

段格式与口径定义在 `stability_output_3d.hpp`，求解器是
`stability_path_3d.hpp::solveArcLengthPath3D`（球面弧长法 / Crisfield
球面约束）。**默认全关**：`*CABLE_BRIDGE` 不给 `STABILITY=1` 时，
`cable_solver.exe` 的既有路径、全部默认参数与结果文件逐位不变。

开启后 `cable_solver.exe` 在 `readModel3D` 的**参考构形**上分流，
输出 `<stem>_stability.txt`（`[BUCKLING] ERROR=nonlinear_state_not_supported`
仍保留，`[STABILITY]` 段置于 `[END]` 前）。该模式**不要求模型含 CABLE**，
不做找形 / 索长迭代 / `[OPT]`，与成桥态闭环完全解耦。

`*CABLE_BRIDGE` 可给的 13 个键（全部有默认值，只有 `STABILITY` 是开关）：

| 键 | 默认 | 含义 |
| --- | --- | --- |
| `STABILITY` | `0` | `1` = 开启独立稳定路径模式 |
| `PATHMETHOD` | `SPHERE` | `SPHERE` = 默认 Crisfield 球面弧长；`RIKS` = Wempner–Riks 正交轨迹，**仅 `STABASIS=STAGE` 起点 opt-in**（REFERENCE / COMPLETION 入口仍写 `ERROR=unsupported_path_method`）；其它值一律同码拒绝 |
| `CTRLNODE` | `0` | 控制节点号；`0` = 未给，内核回 `invalid_control_dof` |
| `CTRLDOF` | `2` | 控制自由度 1~6 |
| `CTRLTARGET` | `1.0` | `\|u_ctrl\|` 达到此值即终止 |
| `DS0` / `DSMIN` / `DSMAX` | `0.02` / `1e-7` / `0.2` | 初始 / 下限 / 上限弧长半径 |
| `PSI` | `1.0` | 弧长约束里 `dλ` 的权重 |
| `MAXPATHSTEP` | `400` | 最大平衡点数 |
| `STABITER` | `30` | 每个平衡点最大校正迭代 |
| `STABTOL` | `1e-7` | 残差相对 `\|Fref\|` 的收敛容差 |
| `STRAIN` | `0` | `0`=工程应变 `N=EA(L−L0)/L0`；`1`=对数应变 `N=EA·ln(L/L0)` |

> `STABTOL` / `STABITER` **必须带 `STAB` 前缀**：`*CABLE_BRIDGE` 既有
> `TOL`（几何闭合容差 `1e-8`）与 `MAXITER`（外层迭代上限 20）属于成桥态
> 闭环，同名复用会悄悄改掉既有算例的默认参数。

```text
[STABILITY]
KIND=spherical_arc_length STATUS=ok BASIS=reference_configuration PATHMETHOD=SPHERE
NSTEP=231 NPOINT=232 CONVERGED=1 CTRLNODE=2 CTRLDOF=2 STRAIN=1 PSI=1
LAMBDA_FINAL=-0.6002445 ERROR=none
I STEP=0 LAMBDA=0 CTRL=0 RES=0 ITER=0 DS=0.01 PIVOT=1 CONVERGED=1
I STEP=1 LAMBDA=0.0031 CTRL=-0.0029 RES=4.2e-09 ITER=3 DS=0.01 PIVOT=0.98 CONVERGED=1
...
```

- `I` 行是**逐平衡点**：`LAMBDA` 为参考荷载放大倍数（不是规范稳定安全系数），
  `CTRL` 为控制自由度位移（带符号，`v = -CTRL`），`RES` 为收敛时自由
  自由度残差范数，`ITER` 为校正迭代数，`DS` 为本步弧长半径。
- `PIVOT = min|diag(U)| / max|diag(U)|` 是**全矩阵** LU 的对角量级比
  （与 CB3D17 `snap_probe` 完全同源）。约束自由度被置 1、自由自由度
  对角量级约 `EA/L`，因此绝对值本来就很小（本基准题约 `5e-9` 且沿路径
  近似恒定）——**它是量级比，不是切线奇异判据**，极限点由 `LAMBDA`
  的转折判定。极限点处 ANSYS 的
  `One indefinite tangent matrix is detected` 是物理标志，不是求解失败。
- 未产出 / 缺参数 / 未收敛写 `KIND=none STATUS=not_applicable` +
  `ERROR=<code>`，不摆空表、不补 0：`zero_reference_load`（无参考荷载）、
  `empty_dof_map`（无可用自由度）、`invalid_control_dof`（控制自由度
  无效或未给）、`arc_length_step_collapsed`（弧长折半到下限）、
  `max_steps_reached`、`solver_exception`、`unsupported_path_method`、
  `no_equilibrium_point`。
- λ 越过极限点后自然下降并可穿过 0 变负（反向荷载），这是荷载控制
  Newton 做不到的下降段。`fem_3d_nl.hpp::solveModel3DNonlinear`
  **仍是荷载控制 Newton**，`NonlinearOptions3D` 默认值一字未动。
- **边界**：默认只有球面弧长法；位移控制 / 线搜索 / 分支屈曲与
  分支切换 / 初始缺陷与缺陷敏感性 / 材料非线性 / CR 梁后屈曲基准题
  均未覆盖。`BASIS=reference_configuration` 明示路径基于参考构形，
  不等于成桥态闭环已具备全过程稳定分析。Riks 只在施工阶段起点
  opt-in（见下），**不**改变上述边界。

#### 第二十次补记：STAGE 起点的 Riks 正交轨迹（`PATHMETHOD=RIKS`）

在 `STABASIS=STAGE STAGEID=<id>` 入口上，`PATHMETHOD=RIKS` 由负例
转为 opt-in 可用。两者跟踪**同一条** `R(u,λ)=F0+λ·Finc−Fint(u)=0`，
只是每步的约束方程不同：

| | `SPHERE`（默认） | `RIKS`（仅 STAGE opt-in） |
| --- | --- | --- |
| 约束 | `duᵀdu + ψ²dλ² = ds²`（球面） | `duR·prevDu + dλ(duF·prevDu + ψ²prevDlam) = 0`（校正增量正交） |
| dλ | 二次方程 + 夹角余弦选根 | **线性方程，唯一解** |
| 输出 | `KIND=spherical_arc_length` / `PATHMETHOD=SPHERE` | `KIND=wempner_riks_orthogonal` / `PATHMETHOD=RIKS` |

- 第一步无前序增量时 RIKS 用球面约束启动，因此球面默认输出逐位不变。
- 本项目 `RIKS` 是 **Wempner–Riks 正交型**；与 ANSYS `ARCLEN` /
  ABAQUS `*STATIC,RIKS` 的球面型**不同源**，不可当作同一算法对拍。
- 只在 `STABASIS=STAGE` 放开：REFERENCE / COMPLETION 入口给
  `PATHMETHOD=RIKS` 仍写 `ERROR=unsupported_path_method`，第 20 项
  `von_mises_bad_method` 负例逐位不变。
- 第 27 项 CTest `riks_stage_stability_3d_benchmark` 用闭式 `λ(v)`
  与 SPHERE/RIKS 双方法交叉验证，详见该目录 `README.md`。

#### 第十九次 ①：成桥态起点基准（`STABASIS=COMPLETION`）

新增第 14 个键 `STABASIS`，默认 `REFERENCE`（**上节口径逐位不变**）：

| 键 / 段 | 默认 | 含义 |
| --- | --- | --- |
| `STABASIS` | `REFERENCE` | `REFERENCE` = 参考构形基准（上节）；`COMPLETION` = 成桥态起点基准；其它值写 `ERROR=unsupported_stability_basis`，不静默降级 |
| `*STABILITY_LOAD` | 空 | 增量参考荷载 `Finc`，格式与 `*CLOAD` 一致：`<node> <dof> <value>`，重复 `(node,dof)` 累加。**不进 `m.loads`**（`readModel3D` 静默忽略本段），成桥态恒载 `F0` 因此不被污染 |

`STABASIS=COMPLETION` 时 `cable_solver.exe` **不提前 return**：先完整走完
找形 / 索长迭代 / 内层 Newton，拿到成桥态收敛位移 `u0` 与最终模型 `m`
（含迭代定出的 `L0`），再在**主链路**结果文件 `[END]` 前写
`[STABILITY] BASIS=completion_state`。平衡方程推广为

```text
R(u,λ) = F0 + λ·Finc − Fint(u) = 0,   u(0) = u0
duᵀdu + ψ²dλ² = ds²                （弧长约束仍对 du，未改）
```

`F0` 与 `fem_3d_nl.hpp::solveModel3DNonlinear` 的 `Fext` **逐项同源**
（节点荷载 + 弹性支承 `k·value` + `CABLE` 自重两端各半），故
`Fint(u0) ≈ F0`；`Finc` 只来自 `*STABILITY_LOAD`。段内 `CTRL` 一律是
**相对起点的控制位移增量**（参考构形起点为 0，与既有输出逐位一致），
`CTRLTARGET` 也按增量判定，避免成桥态已有位移让第一步就误终止。

```text
[STABILITY]
KIND=spherical_arc_length STATUS=ok BASIS=completion_state PATHMETHOD=SPHERE
NSTEP=412 NPOINT=413 CONVERGED=1 CTRLNODE=2 CTRLDOF=2 STRAIN=0 PSI=1
STATE CTRL0=-0.1 F0_NORM=2760825.56 FINC_NORM=500000 RES0=3.1e-09
LAMBDA_FINAL=1.84 ERROR=none
I STEP=0 LAMBDA=0 CTRL=0 RES=3.1e-09 ITER=0 DS=0.002 PIVOT=1 CONVERGED=1
I STEP=1 LAMBDA=0.02 CTRL=-0.00098 RES=2.2e-09 ITER=2 DS=0.002 PIVOT=0.98 CONVERGED=1
```

`STATE` 行只在 `completion_state` 基准出现：`CTRL0 = u0(ctrl)` 用于与
`[U]` 段自洽对拍，`F0_NORM` / `FINC_NORM` 是两份荷载的范数，
`RES0 = |F0 − Fint(u0)|` 是**起点闭合残差**（不是补 0 的占位）。
新增 4 类 `ERROR=` 码：`zero_incremental_load`（`*STABILITY_LOAD` 为空
或全 0）、`unsupported_stability_basis`、`completion_not_converged`
（成桥态闭环未收敛，不拿未收敛位移当起点）、`invalid_initial_state`
（`u0` / `F0` / `Finc` 长度与自由度数不符）。

**两种 λ 不是同一个量**：`BASIS=reference_configuration` 的 λ 放大
**总参考荷载**、`u(0)=0`；`BASIS=completion_state` 的 λ 只放大
**增量荷载**、`u(0)=u0` 且 `F0` 不随 λ 缩放。报告与计算书必须分列，
不得互相冒充。ANSYS 对标必须是「先建成桥态、再在成桥态上做 `ARCLEN`」
的两段口径，单段 `ARCLEN` 只对应参考构形基准。第 22 项 CTest
（`tests/benchmark/completion_stability_3d/`）用 V 形双索单自由度体系的
独立闭式 `λ(v)=[P(v)−F0]/Pinc` 逐点对拍 `MODE=STATIC` / `MODE=TENSION`
两种成桥态闭环。**第十九次 ②（2026-11-15）** 已把真实斜拉桥
（CB3D21，50 节点 / 63 单元 / 16 索）的 ANSYS 两段对标接入
`tests/benchmark/completion_bridge_3d/`（第 23 项 CTest，2392 项
黄金值）：`BridgeStudio/ansys_bridge_completion.py` 用 `MODE=STATIC`
+ 显式 `L0` 同源生成 FEM `.dat` 与 ANSYS `.inp`（16 根索
`L0 = L_design/(1+EPS0)`、`INISTATE eps ≡ EPS0`），
step1 `TIME=1` 建成桥态、step2 荷载控制主 job 用
`λ=(TIME−1)·LAMMAX` 与 `ΔUZ=UZ−UZ_step1` 逐子步对拍，
`ARCLEN` job 只作终点交叉验证。**不用反力求和**（完整斜拉桥上
`ΣRF,FZ` 随加载反而下降）。② 时 `MODE=COMPLETION` 索长迭代改写
`L0` 导致 `u0` 与 `m` 不同源（CB3D10 实测 `RES0=3.15 MN`），
故用 `STATIC` 绕开并把缺陷登记为独立后续项。
**第十九次 ③a（2026-11-15）已实质修复该缺陷**：
`fem_3d_nl.hpp` 的 `CableLengthResult3D` /
`ErectionGeometryResult3D` / `CompletionStateResult3D` 增加
`Model3D basisModel`，`cable_solver.cpp` 在
`STABASIS=COMPLETION` 且 `MODE=TENSION/COMPLETION` 时把与 `u0`
同源的最终模型交给 `[STABILITY]` 装配（`MODE=STATIC` 与悬索桥
找形仍用主链路模型），并加自由度结构一致性检查，不一致写
`ERROR=invalid_initial_state`。CB3D10 `RES0/|F0|` 从 `1.06`
降到 `2.502e-9`、首步 λ 由负转正；`MODE=TENSION` 的
`vshape_tension` 起点也从 `RES0=0.0151 N` 改进到 `2.84e-8 N`。
第 24 项 CTest（`tests/benchmark/completion_basis_3d/`）冻结
4 个 case、110 项检查。③a 另在 CB3D13 上核对
`[STABILITY]` 与 5 个 `[ERECTION*]` 段**并列输出、互不污染**
（起点仍是成桥态，不是施工阶段中间态），并新增第 25 项 CTest
（`tests/benchmark/bridge_limit_point_3d/`）：真实斜拉桥
**越过极值点 / 下降段** FEM 球面弧长 vs ANSYS 两段 `ARCLEN`
（CB3D22，FEM `λ_max=1.624941`、下降段 207 步；
ANSYS `λ_max=1.622748`，两 job 0 error）。

#### 第二十次 ③b：施工阶段中间态起点基准（`STABASIS=STAGE`）

新增第 15 个键 `STAGEID`，并把 `STABASIS` 的取值扩到第三种
`STAGE`（**REFERENCE / COMPLETION 两种口径逐位不变**）：

| 键 / 段 | 默认 | 含义 |
| --- | --- | --- |
| `STABASIS` | `REFERENCE` | `REFERENCE` = 参考构形；`COMPLETION` = 成桥态起点；`STAGE` = 指定施工阶段中间态起点；其它值写 `ERROR=unsupported_stability_basis` |
| `STAGEID` | `-1` | 只在使用 `STABASIS=STAGE` 时读取；按 `*STAGE` / `*STAGE_LOAD` 的阶段编号查找。**找不到该阶段写 `ERROR=stage_not_found`**，不静默降级为成桥态或参考构形 |

`STABASIS=STAGE` 时 `cable_solver.exe` 走独立的
`runStageStabilityMode()`：先用 `solveModel3DStagesNonlinear()`
逐阶段求**真实共转列式全量平衡态**（每阶段只含已激活单元、累计
阶段荷载、当前 `L0`），按 `STAGEID` 取出
`NLStageResult3D` 的 `(u, model, dm)`，再装配
`R(u,λ) = F0 + λ·Finc − Fint(u)`，`u(0) = u_stage`。
`F0` 来自 `pick->model.loads` + 弹性支承 `k·value` + CABLE 自重，
`Finc` 仍只来自 `*STABILITY_LOAD`。`fem_3d_nl.hpp::NLStageResult3D`
为此新增 `Model3D model` 字段并在每阶段求解后回传，使基准模型与
`u_stage` 同源（对应 ③a 的 `basisModel` 设计决策）。

结果文件为 `<stem>_stage_stability.txt`（不是
`<stem>_stability.txt` / 主链路结果文件），段顺序为
`[STAGES]` → `[BUCKLING]` → `[STABILITY]` → `[END]`：

```text
[STAGES]
NSTAGE=3
S ID=1 CONVERGED=1 NELEM=2 NDLOAD=2 NDOF=12 U_NORM=0.0013465772038272
S ID=2 CONVERGED=1 NELEM=3 NDLOAD=2 NDOF=12 U_NORM=0.0013465772038272
S ID=3 CONVERGED=1 NELEM=3 NDLOAD=2 NDOF=12 U_NORM=0.0020237470517885
[BUCKLING]
NMODES=0 NDOF=0 BASIS=linear_elastic
ERROR=nonlinear_state_not_supported
[STABILITY]
KIND=spherical_arc_length STATUS=ok BASIS=stage_state PATHMETHOD=SPHERE
NSTEP=133 NPOINT=134 CONVERGED=1 CTRLNODE=2 CTRLDOF=2 STRAIN=0 PSI=1
STATE CTRL0=-0.00095217387221742 F0_NORM=14142.135623731 FINC_NORM=28284.271247462 RES0=8.9649516028116e-09
STAGE=2 NELEM=3 NDOF=12
LAMBDA_FINAL=2.5757758309031 ERROR=none
I STEP=0 LAMBDA=0 CTRL=0 RES=8.9649516028116e-09 ITER=0 DS=0.01 PIVOT=1 CONVERGED=1
...
[END]
```

`STAGE=` 行只在 `stageId >= 0` 时出现，`NELEM` / `NDOF` 取自选中
阶段的同源模型；`[STAGES]` 的 `NELEM` 逐阶段留痕，用来证明选中的
确实是**中间态**（例如阶段 1 `NELEM=2` → 阶段 2 `NELEM=3`）。
`STATE` 行口径与 `completion_state` 相同：`CTRL0 = u0(ctrl)` 是
阶段中间态已有的控制位移（非零），`RES0 = |F0 − Fint(u0)|` 是
起点闭合残差；段内 `CTRL` 仍是**相对起点的增量**。
三种 `BASIS` 的 λ 与起点各不相同，报告与计算书必须分列：

| `BASIS` | 起点 `u(0)` | λ 放大的荷载 |
| --- | --- | --- |
| `reference_configuration` | `0` | 全部参考荷载 |
| `completion_state` | 成桥态 `u0` | 仅 `*STABILITY_LOAD` 增量荷载，成桥态 `F0` 恒定 |
| `stage_state` | 指定施工阶段 `u_stage` | 仅 `*STABILITY_LOAD` 增量荷载，该阶段累计 `F0` 恒定 |

ANSYS 对标仍是「先求同一阶段平衡态（`step1 TIME=1`），再在
该状态上加载」的两段口径：`step2` 写
`F_end = F_orig + LAMMAX·PINC` 且 `TIME = 1 + LAMMAX`，
因此 `λ = TIME − 1`（不用反力求和）。第 26 项 CTest
（`tests/benchmark/stage_stability_3d/`，214 项检查）用 CB3D23
的 15 份冻结证据离线守卫该口径，含 `STAGEID=99` 负例
`ERROR=stage_not_found` 与当前二进制逐字节重放。

**如实边界**：`STAGE` 是独立 opt-in（默认 `REFERENCE`、
`STABILITY=0` 输出逐位不变）；CB3D23 是 4 节点 / 3 杆 `TRUSS`
浅拱研究构型，不是真实桥梁施工阶段，两侧同源加 `UX` 导向约束
消除一阶运动机构；轴向应变取约 `2e-4` 以避开 `LINK180` 默认
Almansi 应变与 FEM 共转工程应变的系统性差异。Riks 正交弧长已在
`STAGE` 起点 opt-in 并由第 27 项 CTest 闭环（闭式 + 双方法交叉），
但位移控制 / 线搜索、分支屈曲与分支切换、初始缺陷、材料非线性、
动力 snap-through 仍未覆盖，能力矩阵该行继续标 `P` 不标 `Y`
（§2.5 / §2.6）。

> **2026-11-16 第二十二次收口（任务 #165）**：上文"五项仍未覆盖、继续标
> `P`"为历史记录、保留不删。第二十一次已在独立 opt-in 层补齐五项力学
> （① 位移控制 / 线搜索、② 初始缺陷、③ 材料非线性、④ 分岔切换、
> ⑤ 动力 snap-through，第 28—32 项 CTest），三阶段验收口径全部走完、
> 干净构建 `ctest` 32/32 全绿，**能力矩阵「非线性稳定全过程」3D 格已由
> `P` 推 `Y`**。该 `Y` 的边界：全部 opt-in 默认关闭、`STABILITY=0` 既有
> 输出逐位不变，五项力学在 `snap_probe` / `mat_nl_probe` / `dyn_probe`
> 独立探针层不进 `cable_solver` 默认求解链，`.dyn` 动力与 ANSYS 瞬态
> 动力学不同源，λ 不是 JTG 稳定安全系数。详见 `BridgeStudio/B类后续项
> 接入规格.md` §6 第二十二次记录。

### 带约束成桥目标索力优化过程量（`[OPT]`）

段格式与口径定义在 `cable_opt_3d.hpp`。`OPTIMIZE=1` 时内核先解一个带箱
约束的二次型，得到目标索力 T\* 并写回 `*CABLE`，随后 `TENSION` /
`COMPLETION` 仍走各自既有的「命中 T\*」路径。**优化只负责定目标，不另造
闭环**。未请求优化时写 ERROR 段，既有索力口径逐位不变。

下面这份是 48 索算例 `OPTIMIZE=1 / OPTOBJ=MINENERGY / OPTBALANCE=0` 的
**守卫拒绝**实测：优化数学上收敛，但体系判据未满足，内核没有写回 T\*。

```text
[OPT]
KIND=constrained_cable_force STATUS=system_check_rejected
OBJECTIVE=MINENERGY START=GIVEN OBJECTIVE_KIND=NORMALIZED
NCABLES=48 NMOMENTS=128 NBALANCE=0 IRLS=0
NITER=196 CONVERGED=1 CONVBY=projected_gradient APPLIED=0
TMIN=28056.32906 TMAX=2104224.68 TMAXSRC=DEFAULT_1.5_RIGID
MPEAK_KIND=LINEAR_BARE
MPEAK0=35504728.63 MPEAK=29328621.44 BAL0=0 BAL=0
MPEAK_FINAL_KIND=NOT_APPLICABLE
MPEAK_FINAL=0
SYSCHECK=GUARDED AVAILABLE=1
SYSCHECK_LIMITS DECKSHARE_MIN=90 DECKSHARE_MAX=100 ADJRATIO_MAX=1.5
SYSCHECK_PRED DECKSHARE=89.04 SUPPORT_KN=3944.29 ADJRATIO=31.98 AT_X=261.25,267.5
SYSCHECK_FINAL_KIND=ORIGINAL_TENSIONS
SYSCHECK_FINAL DECKSHARE=99.31 SUPPORT_KN=250 ADJRATIO=1.08 AT_X=248.75,255
SYSCHECK_PASS=0 REJECT=system_deck_share_low,system_adjacent_jump
I 0 1 ...          ; <irls> <iter> <归一化目标> <max|M|(N·m)> <BAL(N)> <相对步长>
T 1 ...            ; <序号> <T0(N)> <T*(N)> <lo(N)> <hi(N)>
```

三条全过时则写 `STATUS=ok`（或 `not_converged`）、`APPLIED=1`、
`SYSCHECK_PASS=1 REJECT=none`、`MPEAK_FINAL_KIND=GIRDEREND_FINAL`、
`SYSCHECK_FINAL_KIND=OPTIMIZED_TENSIONS`。

- `OBJECTIVE=MINMAXM`（IRLS 逼近 min max|M主梁|）| `MINENERGY`（最小裸
  结构弯曲应变能）；`START=GIVEN`（`*CABLE` 段全给了目标索力）|
  `RIGID`（刚性支承连续梁法解析起点）。
- **三组量分属不同口径，段里各写一行 KIND**：`MPEAK0`/`MPEAK` 是去掉
  索后的裸结构线性化影响矩阵量，只用于优化目标；`MPEAK_FINAL` 由
  `cable_solver` 从本次 `[GIRDEREND]` 回填，是成桥态实际 `max|My|`；
  `I` 行的目标值是 `x = T/Tscale` 的**无量纲归一化值**。实测可能反向
  变化，**不得互相相减当作"弯矩改善量"**，也不得拿线性化目标冒充成桥态
  效应。未优化基线需另跑 `OPTIMIZE=0` 取 `[GIRDEREND] max|My|` 对拍。
- `APPLIED=0` 表示 T\* **未写回** `*CABLE`（求解失败、线性化目标不降
  反升，或体系守卫拒绝）。此时 `T` 行只是过程量，不能当设计索力，
  `MPEAK_FINAL_KIND=NOT_APPLICABLE`。`STATUS=objective_not_improved`
  / `system_check_rejected` / `not_converged` 都如实标注，不摆空表、
  不冒充通过。数学守卫 `objective_not_improved` 优先于体系守卫，但
  `REJECT` 行仍如实列出体系判据的超限原因码。
- **体系守卫 `SYSCHECK`（默认 `SYSGUARD=1`）**：优化目标只有弯矩、约束
  只有索力箱，只盯目标会得到「数学收敛、体系不可用」的 T\*。内核在
  **写回 T\* 之前**用与计算书工程校核表同一口径预估三条体系判据，
  不合格就不写回：
  - `DECKSHARE > DECKSHARE_MIN`（默认 90 %）：索承担桥面恒载比例，
    `100·Σ(T·ez)/DECKLOAD`，严格大于才算通过；
  - `DECKSHARE ≤ DECKSHARE_MAX`（默认 100 %）：超过即支座上拔；
  - `ADJRATIO ≤ ADJRATIO_MAX`（默认 1.5）：按支座断面分跨、跨内按
    锚点 x 排序取相邻 `max(Ti,Tj)/min(Ti,Tj)` 的最大值。
  `SYSCHECK_PRED` 用 T\* 预估（守卫依据），`SYSCHECK_FINAL` 用**成桥态
  实测索力**回填；`APPLIED=0` 时后者是原方案实测，故
  `SYSCHECK_FINAL_KIND=ORIGINAL_TENSIONS`，不是 T 行过程量。
  `REJECT` 原因码：`system_deck_share_low` / `system_support_uplift` /
  `system_adjacent_jump`。`SYSGUARD=0` 仅供诊断，写 `SYSCHECK=OFF`、
  `SYSCHECK_PASS=NA`，只记录不拦截；`DECKLOAD` 缺失或支座断面不足 2 个时
  写 `SYSCHECK=NOT_AVAILABLE AVAILABLE=0`，不假判合格也不假判失败。
  可用 `SYSDECKMIN` / `SYSDECKMAX` / `SYSADJMAX` 覆盖限值。
  这三条是**体系合理性判据，不是规范条文**，也不构成设计合格判定。
- `TMAX=0`（缺省）并不是"不限上界"：不给上界时优化器会把索力集中到
  少数索上（48 索实测 0.68~1.40 MN 被推到 0.14~6.67 MN），工程上不可用。
  程序默认取 `1.5 × RIGID 起点最大索力`，段里写
  `TMAXSRC=DEFAULT_1.5_RIGID`；这是**程序口径不是规范限值**，可用
  `TMAX=` 显式覆盖（`TMAXSRC=USER`）。
- 塔顶水平力平衡 `NBALANCE` 条是**软约束罚项**，与弯矩目标存在权衡。
  实测 48 索算例开启 `OPTBALANCE=1` 且用 `MINMAXM` 时，两者冲突会让
  线性化弯矩峰值反而升高，此时守卫拒绝采纳；`MINENERGY` 与
  `OPTBALANCE=0` 的组合已验证稳定收敛。
- `ERROR` 段：`no_optimization_requested`（默认 `OPTIMIZE=0`）、
  `not_applicable_suspension_formfinding`（悬索桥找形不适用）、
  `no_cables` / `bare_structure_is_mechanism` / `no_girder_moments` 等。
  旧内核无段由前端写 `no_opt_section`。

优化轮数、收敛率、目标下降幅度都**不构成设计规范意义上的合格判定**。

### 活载梁内力包络（`[GIRDER_LIVE]`）

`cable_solver` 也读 `*LANE_3D`（见「三维车道荷载」一节），在成桥态基础上
算**活载梁内力包络**：对每条车道、每根主梁两端，求 `N`/`My`/`Vz` 的
`min/max` 包络，输出为 `[GIRDER_LIVE]` 段。`[GIRDEREND]` 是恒载标准值，
`[GIRDER_LIVE]` 是活载包络，两者配对做荷载组合。

两条必须写死的能力边界：

1. **影响线在成桥态一致切线刚度上线性化**，不是线弹性装配——张紧索的切线
   刚度远大于其弹性刚度（Ernst 模量），用 `EA/L` 会把索算软、活载内力严重
   失真。这是几何非线性桥梁活载分析的标准做法。
2. **梁几何刚度（P-Δ）按一阶略去**：恒载已由非线性求解精确算入，活载增量
   用切线刚度求位移、再用线性弹性刚度提取梁端内力。梁的 P-Δ 是二阶小量。
3. **横向影响面用横向分布系数法近似**：单梁模型横向只有一个节点，严格横向
   影响面（横向单位力移动的响应面）需要梁格/板壳。这里按规范把横向布载折
   成 `LANE_COUNT·REDUCTION·ECCENTRICITY` 一个系数乘到纵向包络上，偏载增大
   系数是经验值，严格做法需梁格模型。

缺省车道：模型没写 `*LANE_3D` 时，内核自动识别主梁纵向链（判据
`|Δx| >= max(|Δy|, |Δz|)` 的水平 BEAM，排除塔柱与横梁）作单车道，并按
`CODE=JTG_D60` 生成车道荷载。识别不出则 `[GIRDER_LIVE]` 留空，调用方按
「未定义车道」提示，不静默当作无活载。

悬索桥额外多几行：`susp_system=` / `H_kN=` / `sag_m=` / `sag_target_m=` /
`span_m=` / `sag_ratio=` / `hanger_count` / `girder_N_max_kN` 等。
悬索桥的 `closure_err` 是**预变形量** `max|u|`（把设计构形放成成桥构形
需要预加的偏移），不是斜拉桥那个"几何闭合误差"。

协作体系（`SYSTEM=COOP`）另在 `[COOPERATIVE]` 段给四类独立残差，任一
超容差则 `coop_ok=0`：

| 残差 | 含义 | 容差 |
|---|---|---|
| `r_main` | 主缆矢高与水平力找形闭合（`(sag−sag_target)/sag_target`） | `1e-3` |
| `r_stay` | 斜拉索目标索力命中（各索 `|T−T_target|/T_target` 取最大） | `1e-2` |
| `r_girder` | 加劲梁变形（相对量 `closure_err/span`，约 L/1000 量级） | `1e-3` |
| `r_tower` | 塔顶两侧斜拉索水平力不平衡（`|H_side−H_main|/max`） | `0.05` |

`r_girder` 用相对量而非绝对位移：悬索/协作路径的成桥位移是弹性压缩量级，
不能套斜拉桥几何闭合的 `TOL=1e-8` 绝对判据。`coop_tower_H_residual_kN`
是塔两侧水平力差的绝对量（kN），供报告直接用；`coop_susp_share_pct` /
`coop_stay_share_pct` 是暂用的分担比例诊断量，机制验证算例里斜拉索分担
仅约 0.13%，**不代表真实均分协作桥**，真实比例属阶段二建造器口径。

### 逐车道并发活载影响线（`[GIRDER_LIVE_STATE]`，`LIVE_STATE=1` opt-in）

`*CABLE_BRIDGE LIVE_STATE=1` 时，在成桥态一致切线刚度下对每条车道、每根
主梁两端输出 `N`/`My`/`Vz` 的**逐位置完整状态影响线**（与 `[GIRDER_LIVE]`
的分量包络互补；`LIVE_STATE=2` 等非法值显式拒绝）。段格式：

```text
[GIRDER_LIVE_STATE]
schema=bridgestudio.cable_live_state_influence
schema_version=1
basis=completion_state_tangent_stiffness_linearized_live_load
lane_count=N
L<lane> npos=... q=... p=... impact=... reduction=... lane_count=... eccentricity=... factor=... weights=... nodes=...
T <lane> E<elem><end> N=... My=... Vz=...
```

`L` 行给车道定义（`factor = impact×reduction×lane_count×eccentricity`、
逐位置权重、节点链），`T` 行给逐梁端逐分量的位置响应族
`R(k) = factor·(q·qArea + p·eta[k])`。消费方按「同一车头位置 x」把多车道
响应逐分量求和构造**并发完整状态**，再与 `[GIRDEREND]` 恒载组合——不把
各车道独立包络角点冒充血缘。默认 `LIVE_STATE=0` 不输出该段，冻结参考
除新增段外逐字节一致；不含几何非线性活载重解与车桥耦合。

---

## 附录：单元级探针参数文件（不是 `.dat`）

有四个 CLI 走**独立的纯 ASCII 参数文件**，不经 `readModel3D()` / `*ET`：

| CLI | 输入 | 用途 | 同源导出方 |
|---|---|---|---|
| `cable_sag_probe.exe` | `*.sag`（`E= / A= / LH= / NSEG=` + `C <id> <W> <L0> <amp>`） | 索垂度 / Ernst 闭式，对标分段 LINK180 索链 | `BridgeStudio/ansys_bridge_sag.py` |
| `beam_nl_probe.exe` | `*.beam`（`G <gid> key=...` + `C <cid> <gid> <CIRCLE\|PDELTA> <lambda>`） | 共转 CR 梁大转动 / 梁柱 P-Δ，对标 BEAM188 + NLGEOM | `BridgeStudio/ansys_bridge_beamnl.py` |
| `snap_probe.exe` | `*.snap`（`G g1 E= A= B= H= PREF= ...` + `C <cid> g1 DS= PSI= STRAIN=`） | 球面弧长法后屈曲 / snap-through 全过程，对标 LINK180 + ARCLEN | `BridgeStudio/ansys_bridge_snap.py` |
| `frame_probe.exe` | `*.frame`（`G <gid> E= G= A= IY= IZ= J= B= H= NELEM= PREF= ...` + `C <cid> <gid> DS= PSI= TAG=`） | 共转 CR 梁刚接框架后屈曲全过程，对标 BEAM188 + ARCLEN | `BridgeStudio/ansys_bridge_frame.py` |

> 另有 `STABILITY=1` 把**同一球面弧长法内核**接入 `cable_solver.exe`
> 主链路：它走本文正文的 `.dat`（经 `readModel3D()`），**不是**上表
> 这三条独立参数文件链。见「非线性稳定全过程（`[STABILITY]`）」章
> 与 `tests/benchmark/stable_path_3d/README.md`。

`*.beam` 的组参数键为
`E G L A IY IZ J NELEM LOADSTEPS MAXITER TOL Q`；`CIRCLE` 的端弯矩
`M = lambda·2πEI/L`、`PDELTA` 的轴压 `P = lambda·π²EI/L²` 都只由
`lambda` 与组参数派生。`*.snap` 的 `STRAIN=0/1` 分别选工程应变
`N=EA(L-L0)/L0`（内核口径）与对数应变 `N=EA·ln(L/L0)`（ANSYS
LINK180 `KEYOPT(2)=1` 口径）；`DS` 是初始弧长半径，`DSMAX` 控制
极值点附近的采样密度。所有 APDL 与 CLI 都使用同一份导出参数，
不存在第二份手工输入。

**第二十一次力学①（`snap_probe` opt-in，默认全关逐位不变）**：`C` 行可再给
`CTRLMODE=1`（位移控制）、`LINESEARCH=1`（Armijo 回溯线搜索）、
`CTRLSTEP=<幅值>`（每步控制 DOF 位移增量，符号第一步按荷载响应锁定）、
`CTRLNODE` / `CTRLDOF`（控制 DOF，默认 2/2）。位移控制把控制 DOF 相对步
起点的位移增量锁定为 `CTRLSTEP`，λ 由线性约束唯一确定，可越过极值点；
线搜索只改变收敛稳健性、不改变平衡路径（正常步 alpha=1、0 回溯）。
opt-in 时 CSV 追加 `ctrlmode` / `linesearch` / `ctrlstep` / `ls_total_cuts` /
`ls_max_cuts` / `ls_steps_cut` / `ls_min_alpha` 诊断 `S,` 行。控制 DOF 指向
固定端（如 `CTRLNODE=1`）时返回 `singular_control_dof`、不静默推进。这与
ANSYS `ARCLEN`（球面弧长）参数化**不同源**，不是同一算法对拍；第 28 项
CTest `displacement_control_3d_benchmark` 用闭式 `P(v)` 自洽核验。

**第二十一次力学②（`snap_probe` opt-in，默认全关逐位不变）**：`C` 行可再给
`IMPERF=1`（施加线性屈曲模态初始缺陷）、`IMPMODE=<序号>`（0=对称竖向，
1=反对称横向）、`IMPAMP=<幅值>`（长度）。缺陷源由结构自身几何刚度
`(K+λKg)φ=0` 的最低模态决定，按幅值加到节点坐标；TRUSS/CABLE 的
`L0` 同步改成缺陷后弦长，即**无应力几何缺陷**（制造误差型，λ=0 为平衡态）。
opt-in 时 CSV 追加 `imp_ok` / `imp_lambda`（线性屈曲因子，与非线性 λ_max
不同源）/ `imp_dx2` / `imp_dy2` / `imp_maxphi` 诊断 `S,` 行；`IMPERF=0`
既有 `.snap` 输出逐位不变。`IMPMODE` 越界返回 `imp_ok=0` 不静默。对称模态
幅值→`λ_max` 单调下降，反对称模态使顶点横向偏移（对称破缺）；第 29 项
CTest `initial_imperfection_3d_benchmark` 用缺陷后几何闭式 `P(v)` /
`λ_cr` 独立核验。与 ANSYS 缺陷分析不同源（这里是线性屈曲模态 + 无应力
几何偏差，非 `UPGEOM`），不在同一算法对拍范围。

**第二十一次力学③（`readModel3D` / CR 梁 opt-in，默认 ELASTIC 逐位不变）**：
`*R` 段可给 `MATKIND=STEEL|CONCRETE`（缺省 `ELASTIC`）、`MATFY=<屈服强度>`、
`MATFT=<抗拉强度>`、`MATNFY` / `MATNFZ`（纤维网格，缺省 8×4）。仅对
`type=BEAM` 且 `MATKIND` 明确的单元启用纤维截面材料非线性：`STEEL`
理想弹塑性（拉压对称，`|Eε|≤fy` 弹性、否则应力截断 `±fy`、切线 0），
`CONCRETE` 受拉 `Eε>ft` 开裂退出（应力/切线 0）、受压线弹性。轴力/双向
弯矩由 Gauss 纤维积分给出（对 `y²,z²` 二阶精确 ⇒ 弹性段与 `Kl12·d`
逐位对齐），一致切线用中心差分自动覆盖 D12/D13/D23 耦合与弹塑性活动集；
端剪力由梁段平衡补齐，扭转保持线弹性。**默认键缺席 → 走原线弹性
`Kl12*d` 路径，逐位不变**。第 30 项 CTest
`material_nonlinear_3d_benchmark` 用独立 Python 纤维积分（numpy Gauss
点）核验单轴平台、矩形塑性铰逐阶段屈服、混凝土开裂与弹性对齐；
与 ANSYS 材料非线性不在同一算法对拍范围。

**第二十一次力学④（`snap_probe` opt-in，默认全关逐位不变）**：`C` 行可再给
`BIFURC=1`（启用分岔点检测与分支切换）、`BIFPIV=<pivotRatio 阈值>`（默认
0.05）、`BIFMODE=<扰动模态序号>`（默认 1）、`BIFAMP=<扰动幅值>`（默认 0，
只检测不切换）、`BIFPIV` 之外一致切线 `|μ_min|/max|diag(Kff)|<1e-3` 确认。
每个收敛点先用已逐点输出的 `pivotRatio` 做轻量入口，再用**当前一致切线
自由子块最小特征值**确认临界点；确认后沿 `computeBucklingModeShape3D`
的模态施加位移扰动（只改位移、不改 `L0`/荷载/求解器），后续弧长步从扰动
构形继续跟踪分岔后分支。opt-in 时 CSV 追加 `M,<cid>,step,modalAmp` 逐点
模态投影行与 `bif_detected / bif_switched / bif_step / bif_lambda /
bif_ctrl_disp / bif_eig_ratio / bif_pivot / bif_max_amp_before /
bif_amp_at_switch / bif_max_amp_after / bif_amp_final` 诊断 `S,` 行；
`BIFURC=0` 既有 `.snap` 输出逐位不变。高拱 von Mises 桁架（`B=1,H=3`）
反对称分岔 `L³=L0·h²` 闭式锚点（先于对称极值点 `L³=B²·L0`）：切换点
`λ` 从主路径 82 降到 26、模态幅值 0.44→1.50，`BIFMODE=0`（对称模态）/
`BIFAMP=0` / 模态越界三类负例不破缺；第 31 项 CTest
`bifurcation_switch_3d_benchmark` 离线核验。属 FEM 自洽深度，不跑 ANSYS、
与 `ARCLEN` 球面型不同源。

**第二十一次力学⑤（`dyn_probe` 独立 opt-in 模块，默认不调用）**：新增
`dynamic_newmark_3d.hpp`，组装一致质量（复用 `assembleMassMatrix3D`）
或行和集中质量矩阵，用 Newmark-β 隐式时间积分 + 每步 Newton 平衡迭代
捕捉惯性驱动的动力 snap-through；质量/刚度比例 Rayleigh 阻尼可选。
输入 `*.dyn`：`G <gid> E=.. A=.. B=.. H=.. PREF=.. DENS=.. [ADDMASS=..]`，
`C <cid> <gid> DYN=1 DT=.. TEND=.. [BETA=.. GAMMA=.. MASSMODE=.. CMASS=..
CSTIFF=.. LOADTYPE=.. TOL=.. MAXITER=.. SNAP=.. STRAIN=..]`；
`LOADTYPE=0/1/2` 分别为阶跃 / 线性爬升 / 半正弦荷载，`MASSMODE=1`
用集中质量。`DYN=0`（默认）只输出静态闭式锚点 `S,` 行，无 `T,` 行零污染。
输出 `T,<cid>,step,t,lambda,v,vel,acc,residual,iter,kinetic,strain,work`
逐时步行与等效质量、`v_max`、`snap_time` 等 `S,` 行。浅拱 von Mises
两杆在 `P=0.85·P_cr`（**低于静力极限**）阶跃荷载下仍跃越至 `v_max≈1.36`；
一致质量闭式 `m=2·rhoA·L0/3`、集中质量 `m=rhoA·L0`。第 32 项 CTest
`dynamic_snapthrough_3d_benchmark` 用独立 SDOF RK4 时程（步长 1/5）
逐采样点核验位移/速度，并覆盖荷载时程 / 阻尼 / 质量 / 步长加密 / 负例；
与 ANSYS 瞬态动力学不在同一算法对拍范围，FEM 自洽，离线。

`*.frame` 的组参数键为
`E G A IY IZ J B H NELEM PREF TOL MAXSTEPS MAXITER VMAX DSMAX DSMIN`，
case 行键为 `DS / PSI / TAG`。`frame_probe.exe` 在参考构形上组装
Williams toggle 型刚接框架（两端铰支、顶点刚接、每杆 `NELEM` 个
`BEAM`），直接调用 `stability_path_3d.hpp::solveArcLengthPath3D`；
输出 `P,<cid>,step,lambda,v,residual,iterations,ds,pivot` 逐平衡点行、
`S,<cid>,key,value` 派生量行与 `E,<cid>,error` 负例行。派生量里
`lambda_max` 取**第一个 λ 局部极大**（框架翻越后强硬化，全局最大
通常落在终点）、`lambda_global_max` 只作对照；`k0_fem` 是内核参考
构形 `K0` 的初始切线刚度，与两份纯 Python 线性刚架刚度实现互为
独立锚点。BEAM188 侧用 `KEYOPT(3)=2` + `MP,GXY = G×1000` 退化到
EB 口径，`IY=IZ` 消除局部轴约定差；判据区间限定 `0 ≤ v ≤ VMAX`。
力学内核与 `fem_3d_nl.hpp` / `stability_path_3d.hpp` 一字未改。

四份参数文件都只做**单元级 / 单构件级**对标，不生成 `ModelSpec3D` 模型；
完整口径与冻结黄金值见
`tests/benchmark/cable_sag_ansys_3d/README.md`、
`tests/benchmark/beam_nl_ansys_3d/README.md`、
`tests/benchmark/snap_through_ansys_3d/README.md` 与
`tests/benchmark/frame_postbuckling_3d/README.md`。

## B2c：dφ-κ0 龄期松弛耦合（opt-in，默认关）

`*CREEP` 增加两个键：

```text
*CREEP PHI0=1.0 T0=7.0 BETAH=7.0 POWER=0.3 CHI=0.8 K0COUPLE=1 K0T=7.0
```

`K0COUPLE=1`（或 `K0_CREEP=1`）开启耦合；`K0T` 给模型级 κ0 加载龄期
`tκ`（天，0=用 `T0`）。`*EN` 行可写 `K0T=` 覆盖单个单元的 `tκ`：

```text
*EN,1,1,2 K0Z=0.01 K0T=7
```

耦合律：`φκ(t)=φ0·((t−tκ)/(βH+t−tκ))^power`，`Eeff(t)=E/(1+χ·φκ(t))`。
该 `Eeff` 同时用于装配刚度、κ0 等效固端矩与共转链；自由弯曲仍满足
`χφ` 消去自平衡。开启耦合后旧 `*STAGE DPHI=` 等效荷载关闭，避免同一
应力被 `χφ` 与 `Δφ` 各松弛一次；未写 `K0COUPLE` 时完全保持旧口径。
阶段 `TIME=` 必须单调不减；开耦合但无 `K0Y/K0Z` 单元显式报错。
