# FEM 输入数据格式说明书（新格式）

## 1. 总体约定

- 所有关键字**大小写不敏感**（`*mp` 与 `*MP` 等价）。
- 统一采用 SI 单位：长度 `m`，力 `N`，应力/弹性模量 `Pa`，质量 `kg`，重力加速度 `m/s²`，温度 `℃`；车道均布荷载用 `N/m`，集中荷载用 `N`。
- 以 `#` 或 `!` 开头的行是注释。
- `*MP`、`*R` 数据行的行尾可以用 `!` 追加注释（不含 `=` 的字段会被忽略）。
- 解析分两步：先做**预处理**（`*FILL`、`*DO … *ENDDO`），把文件展开成普通行，再做正式解析。
- 二维结构统一按**每节点 3 个自由度**编号：
  - `1` = u(x)，`2` = v(y)，`3` = θ（转角）。
  - 桁架（TRUSS）、只受拉索（CABLE）、只受压杆（STRUT）只用 1、2；梁（BEAM）用 1、2、3。

---

## 2. 预处理宏

### 2.1 `*FILL` —— 直线等分生成节点

```text
*FILL a b
```

用**已存在**的节点 a、b 的坐标，在两点连线上线性插值，生成节点 `a+1 … b-1`。

- 要求 `a < b`，且节点 a、b 已在 `*NODE` 中定义。
- 只支持直线等分（拱形等曲线节点仍需显式列出）。

### 2.2 `*DO … *ENDDO` —— 循环

```text
*DO VAR start end [step]
  ... 循环体 ...
*ENDDO
```

- `end` **包含**；`step` 缺省为 `1`；`step` 不能为 0。
- 循环变量名**大小写不敏感**。
- 循环体内支持变量替换，表达式形式：
  - `I`
  - `I+k`、`I-k`
  - `k*I`
  - `k*I+m`、`k*I-m`

  其中 `k` 为正整数，`m` 为正整数。

  示例：`I`、`I+1`、`I-1`、`2*I`、`2*I+1`、`2*I-199`、`I+100`。

- 当前版本限制：
  - 不支持**嵌套循环**。
  - 循环体内不要使用 `*FILL`。

---

## 3. 声明表（声明一次，多处复用）

### 3.1 `*ET` —— 单元类型表

```text
*ET
1 BEAM
2 TRUSS
```

类型取值：

- `BEAM`：梁，3 自由度/节点。
- `TRUSS`：普通桁架，2 自由度/节点，可受拉也可受压。
- `CABLE`：只受拉索，2 自由度/节点，受压时退出工作。
- `STRUT`：只受压杆，2 自由度/节点，受拉时退出工作。

`CABLE` / `STRUT` 用于模拟预应力索、拉压间隙、单向支承等线性开/关问题。

### 3.2 `*MP` —— 材料表

```text
*MP
1 E=2.06e11 ALPX=1.2e-5 DENS=7850
```

| 字段 | 含义 | 单位 | 是否必填 |
|---|---|---|---|
| `E` | 弹性模量 | Pa | 是 |
| `ALPX` | 热膨胀系数 | 1/℃ | 否（温度荷载用） |
| `DENS` | 密度 | kg/m³ | 否（自动自重用） |
| `NU` | 泊松比 | 无量纲 | 否；`>0` 时梁按 Timoshenko 考虑剪切变形 |

### 3.3 `*R` —— 实常数表

```text
*R
1 A=0.08 I=0.02 WT=0.04 WB=0.04 H=1.2 ADDMASS=456.98
2 A=0.001 ADDMASS=4.98
```

| 字段 | 含义 | 单位 | 适用类型 |
|---|---|---|---|
| `A` | 截面积 | m² | 必填（梁、桁架、索、压杆） |
| `I` | 截面惯性矩 | m⁴ | 梁必填 |
| `WT` | 上翼缘抗弯模量 | m³ | 梁（应力用，缺省跳过应力图） |
| `WB` | 下翼缘抗弯模量 | m³ | 梁（应力用，缺省跳过应力图） |
| `H` | 截面高度 | m | 梁（温度梯度用） |
| `ADDMASS` | 附加线质量 | kg/m | 可选 |
| `ISTRN` | 初应变 | 无量纲 | 可选；`CABLE`/`STRUT`/`TRUSS` 用，正值为预拉应变 |
| `K` | 剪切修正系数 | 无量纲 | 可选；矩形默认 5/6，Timoshenko 剪切用 |

---

## 4. 激活命令

```text
*TYPE,1
*MAT,1
*REAL,1
```

设置当前激活的类型 / 材料 / 实常数，作用于其后的 `*EN`，直到再次修改。

---

## 5. 节点

```text
*NODE
1 0.0 0.0
21 100.0 0.0
*FILL 1 21
```

每行：`<节点号> <x> <y>`。

---

## 6. 单元

```text
*EN,eid,nodei,nodej
```

用当前激活的 `*TYPE/*MAT/*REAL` 生成一个单元（`eid` 单元号，`nodei/nodej` 两端节点号）。

```text
*TYPE,1
*MAT,1
*REAL,1
*DO I 1 20
*EN,I,I,I+1
*ENDDO
```

---

### 6.1 `*ANALYSIS` —— 分析类型

```text
*ANALYSIS TYPE=LINEAR
*ANALYSIS TYPE=NONLINEAR TOL=1e-6 MAXITER=50
```

也接受旧式无 `TYPE=` 写法：

```text
*ANALYSIS LINEAR
```

| 取值 | 含义 |
|---|---|
| `LINEAR` | 方案 A：线弹性 + cable/strut 开关迭代（默认） |
| `NONLINEAR` | 方案 C：Newton-Raphson 几何非线性（轴向单元） + cable/strut 开关 |

`TOL` 为 Newton 迭代相对收敛容差，缺省 `1e-6`；`MAXITER` 为最大迭代次数，缺省 `50`。

方案 C 中 `SimplicialLDLT`、`CHOLMOD`、`AMGCL` 等仍作为 Newton 迭代内部的线性求解器使用；若切线矩阵非正定导致 LDLT/Cholesky 类分解失败，可改用 `--solver LU` 或 `--solver BICGSTAB`。

### 6.2 CABLE / STRUT 的初应变与开关规则

轴向单元统一按以下机械轴力计算（**受拉为正**）：

```text
N = E·A/L·ΔL + E·A·ISTRN
```

其中 `ΔL` 是节点位移引起的杆长改变量（沿 i→j 伸长）。

- `CABLE`：仅当 `N > 0` 时保留；`N ≤ 0` 时本单元退出，不提供刚度、不输出内力。
- `STRUT`：仅当 `N < 0` 时保留；`N ≥ 0` 时本单元退出，不提供刚度、不输出内力。
- `ISTRN > 0`：轴向单元处于预拉状态；对 `CABLE` 表示预张紧，对 `STRUT` 表示初始松弛。
- `ISTRN < 0`：轴向单元处于预压状态；对 `STRUT` 表示预压缩，对 `CABLE` 表示初始松弛。
- `ISTRN = 0`：无初应变，普通 `CABLE` 从零轴力开始，只有被拉长才参与工作；普通 `STRUT` 只有被压缩才参与工作。

迭代方式（方案 A）：

1. 初始所有 `CABLE` / `STRUT` 均激活；
2. 组装并求解当前激活单元的线性系统；
3. 按上式检查每个 `CABLE` / `STRUT` 的轴力，违反单向约束的单元置为不激活；
4. 重复第 2~3 步，直到本步没有任何单元状态改变；最多 100 次。

若最终所有 cable/strut 都退出，系统会退化为仅由支座、普通杆件或梁保持稳定；自由节点若完全失去刚度仍会报“零刚度自由度”。

迭代方式（方案 C）：

1. 初始所有 `CABLE` / `STRUT` 均激活，位移从支座指定位移开始；
2. 组装当前构形下的内部力向量和一致切线刚度矩阵，求解 `K_t·ΔU = F_ext − F_int`；
3. 更新位移，并按当前构形的轴力重新判断每个 `CABLE` / `STRUT` 是否激活；
4. 重复第 2~3 步，直到位移增量和自由自由度残差同时满足 `TOL`，且单元激活状态不再变化。

当前方案 C 的几何非线性覆盖 `TRUSS`/`CABLE`/`STRUT`；`BEAM` 仍使用线性欧拉梁切线。轴向单元采用当前构形的工程应变和一致切线，能够反映张紧索的几何刚度效应。

### 6.3 `*PRESTRESS` —— 混凝土梁预应力自动加载

```text
*PRESTRESS
<id> ELEM=<单元列表> P=<张拉控制力> F=<跨中下垂量> E1=<起点偏心> E2=<终点偏心> LOSS=<损失系数> EPS=<筋弹模> APS=<筋面积> METHOD=AUTO
```

例：

```text
*PRESTRESS
1 ELEM=1-10 P=1500e3 F=0.20 E1=0.0 E2=0.0 LOSS=0.85 EPS=195e9 APS=0.001 METHOD=AUTO
```

字段说明：

| 字段 | 含义 | 单位 | 说明 |
|---|---|---|---|
| `ELEM` | 施加预应力的梁单元号 | — | 必须按节点顺序连续，例如 `1-10` |
| `P` | 张拉控制力 | N | 未扣除损失 |
| `F` | 抛物线相对两端连线的跨中下垂量 | m | 向下为正 |
| `E1` | 起点偏心距 | m | 向下为正 |
| `E2` | 终点偏心距 | m | 向下为正 |
| `LOSS` | 总损失系数 | — | 有效预应力 `Pe=P*LOSS` |
| `EPS` | 预应力筋弹性模量 | Pa | `TENDON` 方式使用 |
| `APS`/`AP` | 预应力筋面积 | m² | `TENDON` 方式必填 |
| `METHOD` | `AUTO`/`EQUIV`/`TENDON` | — | 缺省 `AUTO` |

`METHOD` 行为：

- `EQUIV`：把有效预应力换算成梁单元均布横向荷载、端部弯矩和轴力，直接施加到 `BEAM` 单元。
  - 梁组**只有一端** `dof1` 自由时，在该自由端施加轴向压力 `Pe`，另一端由支座反力平衡。
  - 梁组**两端** `dof1` 都自由时（连续梁中间跨、悬臂施工中间段），施加一对自平衡轴压力 `+Pe`（起点）/ `-Pe`（终点）。合力为零，只有本梁组受压，外围结构不承担附加轴力——逐跨张拉的中间跨走这条分支。
  - 两端 `dof1` 都固定时仍报错；`EQUIV` 无法用外荷载模拟弹性缩短，请改用 `TENDON`。
  - 上述轴压力只模拟轴向缩短，不做筋-混凝土协同，也不含摩阻/锚固/松弛/收缩徐变分项损失。
- `TENDON`：自动生成 `CABLE` 预应力筋单元和内部 `RIGID_PIN` 销接刚臂，适合接入 `*ANALYSIS TYPE=NONLINEAR`。
- `AUTO`：`LINEAR` 分析使用 `EQUIV`；`NONLINEAR` 分析使用 `TENDON`。

等效荷载公式：

```text
Pe = P·LOSS
w  = 8·Pe·F/L²
```

`RIGID_PIN` 只约束梁节点与筋节点之间的平动刚体关系，不向筋节点传递弯矩，避免无粘结筋在转向点产生虚假附加弯矩。

端节点即使存在偏心，`RIGID_PIN` 也会通过偏心力臂把 `M=Pe·e` 作用到梁端节点；筋节点本身的转角不参与受力，因此不需要使用梁式刚臂。

**不需要在输入文件中特别注明端节点或内部节点。** 程序按 `ELEM` 给出的顺序自动识别：第一个单元的首节点为起点端节点，最后一个单元的末节点为终点端节点，其余中间经过的节点为内部节点。

`*PRESTRESS` 在整份输入文件读取完成后统一处理，因此 `*ANALYSIS` 写在它前面或后面都可以。

### 6.4 `*PRESTRESS_LOSS` —— 预应力分项损失（JTG 3362-2018 6.2）

先声明一张"损失编号 → 各分项参数"的表，再在 `*PRESTRESS` 里用
`LOSSREF=<编号>` 引用。这样同一套损失参数可以被多组预应力筋复用。

```text
*PRESTRESS_LOSS
1 SIGMA_CON=1395e6 EP=1.95e11 EC=3.45e10 FPK=1860e6 MU=0.25 K=0.0015 THETA=0.2 X=10 DELTA_L=0.006 L=10 T1=15 T2=35 SIGMA_PC4=8e6 SIGMA_PC6=8e6 PSI=1.0 ZETA=0.3 ECS=2e-4 PHI=2.0 RHO=0.005 RHOPS=1.0 POST=1

*PRESTRESS
1 ELEM=1-4 P=1500e3 F=0.20 E1=0.0 E2=0.0 LOSSREF=1 METHOD=EQUIV
```

每行：`<编号> KEY=VALUE …`，键名不区分大小写。

| 键 | 对应分项 | 单位 | 含义 |
|---|---|---|---|
| `SIGMA_CON` | — | Pa | 张拉控制应力 σcon |
| `EP` / `EC` | — | Pa | 预应力筋 / 混凝土弹性模量 |
| `FPK` | — | Pa | 预应力筋抗拉强度标准值 |
| `MU` `K` `THETA` `X` | σl1 摩擦 | — / 1/m / rad / m | `σl1 = σcon·[1−e^−(μθ+kx)]` |
| `DELTA_L` `L` | σl2 锚具变形 | m | 默认 `σl2 = ΣΔl/l·Ep`；`L2ANTI=1` 时按附录 G 反摩擦（见下文） |
| `L2ANTI` `L2REPX` | σl2 反摩擦 opt-in | — | 默认 `0/0` 不写；`L2ANTI=1` 按附录 G，`L2REPX` 目前只支持 `0`（张拉端 x=0 代表值），非 0 显式拒绝 |
| `T1` `T2` | σl3 温差 | °C | `σl3 = 2(t2−t1)`，加热养护 `t2>t1` 时为正损失 |
| `SIGMA_PC4` | σl4 弹性压缩 | Pa | `σl4 = αEP·σpc4`（后张分批张拉取 ΣΔσpc） |
| `PSI` `ZETA` `REBAR` | σl5 松弛 | — | 钢丝/钢绞线：`σl5 = Ψ·ζ·(0.52σpe/fpk−0.26)·σpe`；`REBAR=1` 改为预应力螺纹钢筋的 0.05/0.035σcon |
| `SIGMA_PC6` `ECS` `PHI` `RHO` `RHOPS` | σl6 收缩徐变 | Pa / — | `σl6 = 0.9[Ep·εcs + αEP·σpc6·φ]/(1+15ρ·ρps)` |
| `C2D` `C_SKIP` | σl6 口径 opt-in | — | 默认 `0/0`：ECS/PHI 用户直给；`C_SKIP=1` 显式不参与（`C_SOURCE=2`）；`C2D=1` 用附录 C 显式表值龄期（`C_SOURCE=1`），两者互斥 |
| `EPS0` `PHI0` | σl6 表值（C2D=1 必填） | — | 表 C.1.2 名义收缩系数 εcs0 / 表 C.2.2 名义徐变系数 φ0；C50 以上 32.4/fck 折减由用户承担 |
| `C_RH` `C_H` | σl6 表值（C2D=1 必填） | % / mm | 环境相对湿度（40≤RH<99）/ 构件理论厚度 h=2A/u |
| `C_T0` `C_TS` `C_T` | σl6 龄期（C2D=1 必填） | d | 加载龄期 t0 / 收缩开始龄期 ts / 计算龄期 t，须 t>t0≥ts |
| `POST` | 张拉方式 | — | `1`（默认）后张法；`0` 先张法 |
| `FINAL` | 最终有效预应力 opt-in | — | 默认 `0`：`σpe` 只扣 σl1/σl2/σl4（先张扣 σl2）；`FINAL=1`：再把 σl3/σl5/σl6 从 `σpe` 扣除，`RATIO=最终σpe/σcon`，扣后 ≤0 显式报错 |
| `STAGEEVOL` | 施工阶段龄期演化 opt-in | — | 默认 `0`；仅施工阶段束可用（2D/3D），要求 `FINAL=1`、`C2D=1`、`C_SKIP=0`、阶段 `TIME>0` 且不倒退；按首次张拉阶段 `TIME=t0` 与后续阶段 `TIME=t` 重算 σl6，并以 `ΔPe` 更新已张拉束；可与 `PRESTRESS_OFF/ON` 生命周期同用（放张期间保留首次张拉 `t0` 与理论龄期状态但不施加结构增量，重新激活按当前龄期有效力恢复）；非阶段 `*PRESTRESS` 显式拒绝；2D 演化期间不得改变已张拉束两端轴向约束 |

张拉方式决定有效预应力的组成：后张法 `σpe = σcon − σl1 − σl2 − σl4`，
先张法 `σpe = σcon − σl2`。

`FINAL=0`（默认）保持上述传力锚固应力口径，σl3/σl5/σl6 只作分项明细、
不进入 `σpe`/`Pe`；显式 `FINAL=1` 时 `σpe = 传力锚固σpe − σl3 − σl5 − σl6`，
`RATIO = σpe/σcon`，等效荷载 `Pe=P·RATIO` 使用最终有效比；若最终 σpe≤0
显式报错。该键只改变 opt-in 结果，默认 22 键行与既有 `.dat`/冻结证据逐位不变。
`STAGEEVOL=1` 是仅用于 **施工阶段束（2D/3D）** 的 opt-in 龄期演化：要求
`FINAL=1`、`C2D=1`，且模型全部施工阶段都写 `TIME>0`、按阶段号不倒退。
本束首次张拉阶段以该阶段 `TIME` 作为 `t0`（`t=t0` 时 σl6=0，仍计 σl3/σl5）；
后续阶段以当前阶段 `TIME` 作为 `t`，复用同一 `computePrestressLosses()` 的
附录 C 公式重算 `εcs(t,t0)/φ(t,t0)` 与最终有效比，并由 `solveModel2DStages()`
对已张拉束施加 `ΔPe=P·(ratio_new−ratio_old)` 的增量等效荷载（轴力、端弯矩与
曲线 F 均按同一 EQUIV 公式）；3D 线性增量阶段与非线性全量平衡阶段使用同一
`computePrestressLossesAtAge()` 与 ΔPe 等效荷载口径，并在 3D `*STAGE` 的
`TIME=` 上执行相同龄期规则。非阶段 `*PRESTRESS` 引用该表、阶段 `TIME`
缺失/非正/倒退均显式报错；2D 的 EQUIV 轴向约束依赖当前支座，若演化期间改变
已张拉束两端轴向约束也显式拒绝。
`STAGEEVOL=0` 不写键，旧路径与数值逐位不变。
`STAGEEVOL=1` 可与阶段预应力生命周期 `PRESTRESS_OFF/ON` 同用：放张阶段先按本阶段
`TIME` 演化到当前理论 `Pe(t)`，再施加 `-Pe(t)` 卸载；放张期间继续更新理论龄期状态
但不向结构追加预应力增量荷载；重新激活按首次张拉 `t0` 演化到当前龄期的 `+Pe(t)`
恢复，不重新开启损失时钟。

`LOSS` 与 `LOSSREF` **必须且只能指定一个**：`LOSS=<系数>` 是"总损失打包给
一个数"的简化写法（`Pe = P·LOSS`），`LOSSREF=<编号>` 才是分项计算。
两个都不给或都给出都会报错。`σl2` 默认按直线筋 `ΣΔl/l·Ep`；opt-in
`L2ANTI=1` 按 JTG 3362-2018 附录 G 考虑曲线筋反摩擦：以张拉端 `x=0` 为
代表截面（保守），`Δσd=σl1(l)/l`，`lf=√(ΣΔl·Ep/Δσd)`；`lf≤l` 取
`Δσ=2Δσd·lf`，`lf>l` 取 `Δσ′=Δσd(lf²/l+l)`；无摩擦时退化为直线式。
明细段在有反摩擦时追加 `LF=` / `DSL2D=` / `DSL2PEAK=` / `BRANCH=`；
内核段不输出 `σl2(x)` 沿程分布，BridgeStudio 只把这些同批中间量与模型
录入的束长 L 展开为 opt-in 设计辅助表（不重算、不反算、不接回求解）；
`L2REPX≠0` 与 `ΣΔl≤0` 显式拒绝。

σl6 默认由 `ECS`/`PHI` 用户直给，程序不自动按龄期计算。opt-in `C_SKIP=1`
显式声明 σl6 不参与（σl6=0、`C_SOURCE=2`）；opt-in `C2D=1` 用 JTG 3362-2018
附录 C 显式表值龄期口径：`EPS0`/`PHI0`/`C_RH`/`C_H`/`C_T0`/`C_TS`/`C_T`
全部必填（缺一显式报错），表值由用户按表 C.1.2 / C.2.2 核对录入，程序只按
解析发展公式组装 `εcs(t,t0)=εcs0[βs(t,ts)−βs(t0,ts)]` 与 `φ(t,t0)=φ0·βc`
（βs/βH/βc 见式 C.1.1-5 / C.2.1-6/7，RH 按 C.2.3 取区间代表值 55/80），
**不查表、不调用 `code_loads.hpp` 拟合值兜底**。启用时明细段追加
`C_SOURCE=` / `ECS_DEV=` / `PHI_DEV=` / `BETAS=` / `BETAS0=` / `BETAC=` /
`BETAH=` / `RHREP=`。两开关互斥。見 `tests/benchmark/prestress_loss_creep_2d/`。

### 6.5 `*CABLE_LENGTH2D` —— 2D 平面索长闭合（opt-in，第十三次）

按 opt-in 给若干 `CABLE` 单元指定目标索力 `T*`，由 2D 内核迭代反求各索的
**无应力下料长度** `Lu`（m），命中目标索力。默认**不写该段**；不写时走
原有本构、`.result` 与控制台逐位不变，结果文件写
`KIND=none STATUS=not_applicable` + `ERROR=no_length_request`，不摆空表。

```text
*CABLE_LENGTH2D
LENGTH2D=1 TOLT=1e-6 MAXLENITER=20
<CABLE单元号> <目标索力T*_N>
```

- 参数行（段内第一行）：`LENGTH2D=1` 开启本段；`TOLT` 是唯一收敛判据
  `max|N/T*-1| <= TOLT` 的容差（无量纲，`>0`）；`MAXLENITER` 是最大
  迭代轮数（`>=1`）。
- 目标行：每行 `<CABLE单元号> <目标索力T*_N>`，单元号必须是已定义的
  `CABLE` 单元，`T*` 单位 N 且 `T*>0`；可按需要逐行列出多根索。
- `Element::Lu` 是**独立于几何弦长的无应力下料长度**（m），与
  `*R` / `*EN` 上的初应变 `ISTRN` **不是同一个量**：`ISTRN` 是初始
  应变，`Lu` 是无应力参考长度。`Lu<=0`（未指定）时本构逐位不变
  （`N = E·A/L·ΔL + E·A·ISTRN`）；给定 `Lu>0` 时用无垂度线性杆
  本构 `N = EA·((L-Lu)/Lu + istrn)`。
- 闭式初值 `Lu0 = L*/(1+T*/EA)`，中心有限差分 Jacobian + LM 阻尼
  最小二乘迭代；唯一判据 `max|N/T*-1| <= TOLT`
  （`ERRKIND=tension_rel`，无量纲），不掺线形闭合 / `geomErr` 判据。
- **这是 2D 一层平面索长闭合，不等于 3D 的 `[OPT]` → `[LENGTH]` →
  `[NEWTON]` 三层迭代**：没有垂度 / Ernst 等效模量 / 共转成桥态 /
  闭式影响矩阵 `J=M·D` / 制造线形预抬高。第十四次起另有 opt-in
  `[OPT2D]` 平面索力优化一层（见 §6.6，只 `MINMAXM` + 显式索力箱），
  但 2D 仍无 `SYSGUARD` / `MINENERGY` / `J=M·D` 闭式影响矩阵，
  仍不等于 3D `[OPT]`。
- 结果由 `example_mixed.exe <dat> --length-detail[-only]` 写入
  `<stem>.length.txt` 的 `[LENGTH2D]` 段（`--length-detail-only`
  求解后返回、不写 `.result`）；段字段按 2D 事实取舍，不写
  sag / Ernst / SENS / NJ / J / geomErr / STAGE 占位。详见
  `USER_MANUAL.md` §9.8 末的二维子节。

### 6.6 `*CABLE_OPT2D` —— 2D 平面索力优化（opt-in，第十四次）

按 opt-in 给若干 `CABLE` 单元登记**待优化索**及其显式索力箱
`TMIN` / `TMAX`，并显式登记纳入目标函数的 `BEAM` 单元端弯矩，由 2D
内核求一组建议索力 `T*` 使登记弯矩的 `max|M|` 最小。第十四次起该段
与 §6.5 的 `[LENGTH2D]` 并列为 2D 两层独立、opt-in 力学；默认**不写
该段**，不写时走原有本构、`.result` 与控制台逐位不变，结果文件写
`KIND=none STATUS=not_applicable` + `ERROR=no_opt_request`，不摆空表。

```text
*CABLE_OPT2D
OPT2D=1 TMIN=200000 TMAX=1500000 TOL=1e-7 MAXITER=120 IRLS=4 ROUNDTOL=1e-5
2 1000000
M 1 1
```

- 参数行（段内第一行）：`OPT2D=1` 开启本段；`TMIN` / `TMAX` 是
  **必填的显式索力箱**（`0<TMIN<TMAX`、`BND_SRC=USER`），缺一写
  `ERROR=missing_tension_bounds`、`APPLIED=0`；**绝不猜 3D 的
  `1.5×RIGID`**。`TOL>0` 为收敛容差、`MAXITER>=1` 为投影梯度最大
  轮数、`IRLS` 为 IRLS 指数序列 `p=2/4/8/16` 的档数、`ROUNDTOL>0`
  为解取整容差。
- 索行：每行 `<CABLE单元号> <名义初值T0_N>`，单元必须是已定义的
  `CABLE`、`T0>0`；可逐行列出多根待优化索。
- 弯矩行：每行 `M <BEAM单元号> <end>`，`end∈{1,2}` 指定取该 `BEAM`
  单元的哪一端弯矩；单元必须已定义且类型为 `BEAM`。**内核只把用户
  显式登记的这些梁端弯矩纳入 `max|M|`，不自动识别「主梁」、不补零**。
- 目标只做 `MINMAXM`（最小化登记弯矩集合的 `max|M|`）；**不做
  `MINENERGY`**（2D 无裸结构弯曲应变能柔度 `Fm` / 影响矩阵）。变量是
  无量纲名义索力 `x=T/Tscale`，经
  `Lu(x)=Lgeom/(1+Tscale·x/EA−istrn)` 落到 §6.5 的无垂度线性杆本构；
  用**中心有限差分 Jacobian + IRLS(p=2/4/8/16) + 投影梯度**求解，
  **不是 3D 的 `J=M·D` 闭式影响矩阵**，也不等于 3D
  `[OPT]`→`[LENGTH]`→`[NEWTON]` 三层迭代。
- 结果由 `example_mixed.exe <dat> --opt-detail[-only]` 写入
  `<stem>.opt.txt` 的 `[OPT2D]` 段（`--opt-detail-only` 求解后返回、
  不写 `.result`）。段按 2D 事实取舍：`I` 行逐 IRLS 轮写 `p` /
  `max|M|` / 梯度步，`T` 行逐索写建议 `T` / `TMIN` / `TMAX` /
  `BND_SRC`，`M` 行逐个登记梁端写 `M`，摘要字段写 `STATUS` /
  `CONVERGED` / `CONVBY` / `APPLIED` / `REJECT`。`APPLIED=1` 只表示
  建议 `T*` 被采纳，命中 `T*` 属 §6.5 `[LENGTH2D]` 职责；`T` 行只是
  过程量、不能当设计索力，`[OPT2D]` **不写回 `.dat` / `.result`**；
  峰值不降写 `objective_not_improved` / `APPLIED=0`；结构柔性使
  `Nfinal ≠ T*`。详见 `USER_MANUAL.md` §9.8 末的二维子节。
- **5 条能力边界**（如实保留，不得虚报）：① 只 `MINMAXM` + 显式
  `BEAM` 端弯矩集合，无 `MINENERGY` / 影响矩阵 / 自动主梁识别；
  ② 只显式索力箱 `TMIN` / `TMAX`，无 2D `DECKLOAD` / 塔顶
  `ΣT·cos` / `SYSGUARD` 三判据、不造占位；③ 中心有限差分 Jacobian
  + IRLS + 投影梯度，不是 3D `J=M·D` 闭式影响矩阵、不等于 3D 三层
  迭代；④ 无垂度 / Ernst 等效模量 / 共转成桥态 / 三维制造线形；
  ⑤ `APPLIED=1` 只采纳建议值、不命中 `T*`、不写回，能力矩阵该格
  `2D=P` 仍 `P ≠ Y`、不等于 3D `[OPT]`。

## 7. 约束与荷载（编号支持 `a-b` 区间）

以下各段里，节点号、单元号、自由度号都可以写成单个编号，也可以写成区间 `a-b`（包含两端）。

### 7.1 `*BOUNDARY` —— 支座约束

```text
*BOUNDARY
1 1-3 0.0        ! 节点1 的 u、v、θ 全固定
21 2-3 0.0       ! 节点21 的 v、θ 固定
```

每行：`<节点|区间> <dof|区间> <值>`。

第四列可选 `K=<刚度>`，写成弹性支承：`<节点|区间> <dof|区间> <值> K=<刚度>`。
`K>0` 时该自由度不是刚性约束，而是接一根刚度 `K` 的接地弹簧；`<值>` 为弹簧的
基准位移（通常 0，非零即弹簧沉降）。

```text
*BOUNDARY
1 1-3 0.0
10 2 0.0 K=2.0e6    ! 节点10 的 v 由刚度 2e6 的竖向弹簧支承
```

### 7.2 `*CLOAD` —— 节点集中荷载

```text
*CLOAD
6 2 -1000        ! 节点6 的 dof2 施加 -1000
2-5 2 -100       ! 节点2..5 的 dof2 各施加 -100
```

每行：`<节点|区间> <dof|区间> <值>`。

### 7.3 `*ELEMENT_LOAD` —— 单元分布荷载

```text
*ELEMENT_LOAD
1-10 LY -100 -100
```

每行：`<单元|区间> <方向> <q1> <q2>`。

方向 `dir` 取值：

- `GX` / `GY`：全局 x / y 方向；
- `LX` / `LY`：单元局部轴向 / 横向；
- `G<角度>` / `L<角度>`：与全局 X / 与杆轴成指定角度。

`q1`、`q2` 为单元 i、j 两端沿该方向的分布荷载强度。

### 7.4 `*TEMPERATURE` —— 全模型均匀温升

命令式（值写在同一行）：

```text
*TEMPERATURE 25
```

也兼容旧式（`*TEMPERATURE` 后另起一行写值）。

### 7.5 `*ELEMENT_TEMPERATURE` —— 单元温度

```text
*ELEMENT_TEMPERATURE
1-2 UNIFORM 30        ! 单元1..2 均匀温升 30
3-5 GRADIENT 10       ! 单元3..5 温度梯度 10
```

每行：`<单元|区间> UNIFORM|GRADIENT <dT>`。

- `UNIFORM`：单元整体温升。
- `GRADIENT`：梁上下表面温差（需要实常数里有 `H`）。

### 7.6 `*GRAVITY` —— 重力加速度

```text
*GRAVITY
0 -9.81
```

每行：`<gx> <gy>`，用于自动自重。

### 7.7 `*SELF_WEIGHT` —— 显式自重（旧格式兼容）

```text
*SELF_WEIGHT
ALL RHO 7850
```

旧格式文件仍可用。新格式建议改用材料的 `DENS` 自动计算自重（见下）。

### 7.8 `*INFLUENCE` —— 指定影响线响应

```text
*INFLUENCE
1 DISP 3 2
2 REACTION 1 1
3 FORCE 5 M 2
4 STRESS 5 TOP 1
```

每行格式：

- `DISP <节点> <dof>`：节点位移影响线。
- `REACTION <节点> <dof>`：支座反力影响线。
- `FORCE <单元> <N|V|M> <端号>`：单元内力影响线。
- `STRESS <单元> <AXIAL|TOP|BOT> <端号>`：单元应力影响线。

`端号` 为 `1` 或 `2`，表示单元 i 端或 j 端。

### 7.9 `*LANE_LOAD` —— 车道荷载与包络

```text
*LANE_LOAD
1 NODES=1-21 Q=-10.5 P=-360 DIR=GY
```

字段：

- `NODES`：车道纵向节点号，必须按行车方向顺序排列。
- `Q`：均布车道荷载强度，单位 `N/m`，沿 `DIR` 方向，可为负。
- `P`：集中荷载，单位 `N`，沿 `DIR` 方向，可为负。
- `DIR`：`GX` 或 `GY`，缺省 `GY`。
- `METHOD`：`LINEAR`（缺省）或 `NONLINEAR`。

`METHOD` 行为：

- `LINEAR`：保留单位荷载影响线叠加方法；
- `NONLINEAR`：对每个集中荷载位置施加实际 `Q`、`P`，调用非线性求解器直接扫描包络，不通过单位影响线线性叠加。

程序先按方案 A 计算单位移动荷载影响线，再按方案 B 对 `Q + P` 进行最不利加载：

- 均布荷载加载在影响线同号区段；
- 集中荷载放在影响线最大/最小纵标处。

### 7.10 `*CE` —— 约束方程

采用罚函数法实现，兼容现有 LDLT / CHOLMOD / AMGCL 求解器。

```text
*CE_PARAMETER PENALTY=1e12

*CE
1 0.0 2 1 1.0 3 1 -1.0
```

每行格式：

```text
<id> <CONST> <node1> <dof1> <coef1> <node2> <dof2> <coef2> ...
```

表示：

```text
coef1·u(node1,dof1) + coef2·u(node2,dof2) + ... = CONST
```

`*CE_PARAMETER` 可设置全局罚系数 `PENALTY` 或 `ALPHA`，缺省 `1e12`。罚函数形式为：

```text
K_pen = α·c·cᵀ
F_pen = α·CONST·c
```

### 7.11 `*CREEP` / `*SHRINKAGE` —— 混凝土徐变与收缩

第一阶段采用**龄期调整有效模量法 AEMM**：

```text
*CREEP
ALL PHI=2.0 CHI=0.8

*SHRINKAGE
ALL ECS=3.0e-4
```

也可以只对指定单元施加：

```text
*CREEP
1-10 PHI=2.0 CHI=0.8

*SHRINKAGE
1-10 ECS=3.0e-4
```

说明：

- `PHI`：徐变系数 `φ`
- `CHI`：老化系数 `χ`，缺省 `0.8`
- `ECS`：自由收缩应变，正值为缩短
- 徐变按 `E_eff = E/(1 + χ·φ)` 修正单元弹性模量
- 收缩按 `-ECS` 作为等效初应变节点荷载施加
- `ALL` 会作用于所有非刚臂单元；混合钢/混凝土结构建议使用单元范围，避免误把钢束、钢桁架也施加徐变收缩。

### 7.12 `*TEMP_PROFILE` —— 规范竖向温度梯度

```text
*TEMP_PROFILE
1-10 T1=14.0 T2=5.5 A=0.10 B=0.30 H=2.00
```

字段：

- `T1`：梁顶温度
- `T2`：距梁顶 `A` 处温度
- `A`：第二温度控制点距梁顶距离，必须大于 0
- `B`：温度降为 0 的深度，缺省取梁高
- `H`：梁高，缺省取实常数 `H`

内核按三段折线定义温度场（深度 `z` 自截面顶面向下，单位 m）：

```text
z=0   : T = T1
z=A   : T = T2
z=B   : T = 0
z>B   : T = 0
```

注意程序字段与 JTG D60-2015 §4.3.12 符号的对应：**程序 `A` 是 `T2` 所在深度**
（规范通常 0.10 m），**程序 `B` 是温度归零深度**（规范里的 `A_std`：混凝土
`H≥0.40 m` 取 0.30 m、`H<0.40 m` 取 `H-0.10 m`；带混凝土桥面板的钢结构取
0.30 m）。`B` 缺省或 ≤0 时取 `H`。反温差直接把 `T1/T2` 同乘 -0.5。

2D/3D 共用 `temperature_profile.hpp` 的同一份积分：

```text
N_T = ∫ E_eff·α·T(z)·b(z) dz
M_T = ∫ E_eff·α·T(z)·(H/2 − z)·b(z) dz
```

其中 `E_eff` 与刚度同源（含徐变折减时取折减后的有效模量），`α` 取实常数
`ALPHA`，`H` 取温度行 `H=` 或实常数 `H=`。积分结果转成 BEAM 单元轴向力和
端弯矩等效节点荷载；3D 共转非线性则等价为初始轴向应变与初始曲率。

### 7.12.1 `*TEMP_SECTION` —— 截面宽度剖面（opt-in）

缺省时按等效矩形宽度 `b = A_sec/H` 积分（`A_sec` 是 `*R A=` 的截面积），
兼容历史矩形模型。箱形、工形、圆截面或 3D 梁格可显式给出真实宽度剖面：

```text
*TEMP_SECTION
1 0.00 8.0
1 0.25 8.0
1 0.25 0.8
1 1.75 0.8
1 1.75 8.0
1 2.00 8.0
```

每行 `<REAL号> <z> <width>`：

- `REAL号` 是 `*REAL` 编号；积分时按单元的实常数号查找，2D/3D 通用。
- `z` 自截面顶面向下（m），`width` 是该深度处的有效宽度（m）。
- 必须从 `z=0` 开始、覆盖到 `z=H`，`z` 单调不减，宽度非负。
- 相邻两点可取相同 `z` 表示宽度突变（上例顶板底面从全宽 8 m 跳到两腹板
  总宽 0.8 m）；相邻不同段之间宽度线性变化。
- 每段温度/宽度均为线性，3 点 Gauss 积分对分段折线精确；未提供该段时按等效
  矩形回退，因此无温度梯度时该段不写、不影响既有 `.dat`。

温度折线只作用于 `BEAM`（`BEAM7` 暂不支持折线温度）；显式引用不存在或非
`BEAM` 单元会报错。`*TEMP_SECTION` 应描述竖向对称的截面宽度，`H/2` 为截面
形心轴；不对称截面的轴弯耦合不在当前梁单元列式内。

阶段模型必须使用 `*STAGE_TEMP_PROFILE`：

```text
*STAGE_TEMP_PROFILE
2 1-10 T1=14.0 T2=5.5 A=0.10 B=0.30 H=2.0
```

`ALL` 会在施加阶段按当时已激活的 `BEAM` 固化；2D 阶段全量平衡与 3D 非线性
阶段会把这个温度作用保留到后续阶段，但不会自动施加到后续新激活构件。每条
阶段温度行表示该阶段的一次温度增量，因此在多个阶段重复同一条会逐阶段叠加；
若只是永久温度作用跨阶段保留，只需写在开始作用的那个阶段。为兼容历史 2D
模型，含 `*STAGE` 时顶层 `*TEMP_PROFILE` 会被阶段求解忽略（不参与求解），
请统一使用 `*STAGE_TEMP_PROFILE`；3D 阶段模型则显式拒绝顶层温度段。2D 倒拆
保持旧行为（不施加阶段温度）；3D 线性/非线性倒拆显式拒绝阶段温度梯度。

### 7.13 `*STAGE` / `*STAGE_LOAD` / `*STAGE_ELEMENT_LOAD` —— 施工阶段

```text
*STAGE
1 ACTIVE=1-4
2 ACTIVE=5-8 TIME=28.0 PRESTRESS_OFF=1:1
3 PRESTRESS_ON=1:1

*CREEP_CURVE
0.0 0.0
28.0 1.0
100.0 2.0

*SHRINKAGE_CURVE
0.0 0.0
28.0 0.0001
100.0 0.0003

*STAGE_LOAD
1 NODE=4 DOF=2 VALUE=-1000.0
2 NODE=8 DOF=2 VALUE=-2000.0

*STAGE_ELEMENT_LOAD
2 ELEM=5-8 DIR=GY Q1=-5000.0 Q2=-5000.0

*STAGE_PRESTRESS
1 ELEM=1-4 P=1500e3 F=0.0 E1=0.0 E2=0.0 LOSS=0.85
2 ELEM=5-8 P=1500e3 F=0.0 E1=0.0 E2=0.0 LOSS=0.85 PROFILE=0.1,0.25,0.35,0.25,0.1

*STAGE_BOUNDARY
1 NODE=4 DOF=2 VALUE=0.0

*STAGE_UNBOUNDARY
2 NODE=4 DOF=2

*STAGE_CREEP
1 1-4 PHI=1.0 CHI=0.8

*STAGE_SHRINKAGE
1 1-4 ECS=0.0001

*STAGE_TEMP_PROFILE
1 1-4 T1=14.0 T2=5.5 A=0.10 B=1.20 H=1.20

*STAGE_UNLOAD
2 NODE=2 DOF=2

*STAGE_TARGET
1 NODE=2 DOF=1 VALUE=-0.0025

*STAGE_CONTROL
1 STAGE=1 PRESTRESS=1

*STAGE_CONSTRAINT
1 NODE=2 DOF=1 LOWER=-0.01 UPPER=0.01 TYPE=DISP WEIGHT=1.0

*CAMBER
2 2
```

可带目标位移：

```text
*CAMBER
2 2 0.005

*FEEDBACK
2 1 -0.0025
```

含义：

- `*STAGE`：定义阶段号和该阶段激活/钝化的单元。
- `TIME`：阶段龄期，单位天，用于时变曲线插值。
- `*STAGE_LOAD`：指定阶段节点荷载。
- `*STAGE_ELEMENT_LOAD`：指定阶段单元均布荷载。
- `*STAGE_PRESTRESS`：指定阶段预应力，解析时强制 `METHOD=EQUIV`（忽略传入的 `METHOD`）。`LOSS` 与 `LOSSREF` **必须且只能给一个**：
  - 只给 `LOSS`（默认/历史路径）：有效预加力 `Pe=P·LOSS`，`LOSS` 是**总**损失系数，不是 `*PRESTRESS_LOSS` 的分项损失；
  - 给 `LOSSREF=<*PRESTRESS_LOSS 表号>`（第二十五次 opt-in）：内核用与 3D 共用的 `computePrestressLosses()` 算得分项明细与 `σpe/σcon`，有效预加力为 `Pe=P·(σpe/σcon)`。σl2 `L2ANTI/L2REPX`、σl6 `C2D/C_SKIP/EPS0/PHI0/C_RH/C_H/C_T0/C_TS/C_T` 经**同一张表**自动映射，不另立 2D 公式；表号不存在、`LOSS` 与 `LOSSREF` 同时出现均显式拒绝。

  **逐节点偏心 `PROFILE=`（第 74 批 opt-in）**：可写
  `PROFILE=e0,e1,...,eN`（m，**向下为正**，与 `E1/E2/F` 同号），点数必须等于 `ELEM` 链节点数（单元数+1），全部有限；`PROFILE` 与 `E1/E2/F` 互斥（非零混用直接报错）。
  内核以锚固端弦方向 `t` 与法向 `n` 计算各梁节点的筋点 `q_k=p_k−e_k·n`，对相邻节点间的直线筋段施加端点力 `±Pe·u` 与节点力矩 `r×F`（`r=q_k−p_k`），中间节点累加；常量 `PROFILE` 在直梁链上退化为旧 `E1=E2` 的轴压+端弯矩，任意多点/抛物线采样折线可表达。
  使用限制与旧 EQUIV 一致：链两端 `dof1` 均固定时显式拒绝；若阶段损失表启用 `STAGEEVOL=1`，后续阶段的 `ΔPe` 沿用同一组逐节点 `PROFILE` 荷载；生命周期 `PRESTRESS_OFF/ON` 也沿用同一组逐节点 `PROFILE` 荷载（固定束放张施加精确相反的 `-Pe` 荷载、重新激活恢复 `+Pe`；`STAGEEVOL=1` 束放张期间不追加龄期增量，重新激活按当前龄期有效力恢复）。默认不写 `PROFILE=` 时旧 `.dat` 与数值路径逐位不变。

  若引用的损失表显式写 `STAGEEVOL=1`，阶段束按阶段 `TIME` 演化龄期损失：首次张拉阶段以本阶段 `TIME` 为 `t0`（σl6=0），后续阶段重算 σl6 并对已张拉束施加 `ΔPe` 增量等效荷载；要求所有阶段 `TIME>0`、不倒退且 `FINAL=1`、`C2D=1`。该路径暂不支持已张拉束在后续阶段改变两端轴向约束，也不建立真实钢束单元，仍是 EQUIV 近似。

  阶段等效荷载按增量法留在后续阶段（永存预应力），成桥态为各阶段累加。阶段束按输入顺序从 1 编号（与 3D 一致），阶段损失明细行首即 `STAGE<n> P<id>`。

  **阶段预应力生命周期（opt-in）**：`*STAGE` 行可写
  `PRESTRESS_OFF=<张拉阶段>:<束号>,...`（放张）或
  `PRESTRESS_ON=<张拉阶段>:<束号>,...`（重新激活），引用更早阶段张拉的
  阶段束（固定有效系数束，或引用了 `STAGEEVOL=1` 表的演化束）。束号按张拉
  阶段内输入顺序从 1 编号；固定束放张/重新激活施加 `-Pe`/`+Pe`，2D 累计
  荷载求解器中二者与原张拉等效荷载精确抵消/恢复；`STAGEEVOL=1` 束保留首次
  张拉 `t0`，放张阶段先演化到当前龄期理论 `Pe(t)` 再施加 `-Pe(t)`，放张期间
  记录理论龄期状态但不施加结构增量，重新激活按当前龄期有效力 `+Pe(t)` 恢复。
  约束：放张/重新激活阶段被引用束的梁单元须
  仍处于激活状态；只能引用更早阶段且存在的束；同一阶段
  不能同时放张和重新激活同一束；已放张不能再次放张，未放张不能重新激活；
  仅支持 EQUIV 阶段束（固定有效系数、逐节点 `PROFILE` 或 `STAGEEVOL=1` 演化束）；
  `TENDON` 阶段束显式拒绝。线性正装与非线性正装阶段均支持（非线性累计荷载中
  `-Pe`/`+Pe` 精确抵消/恢复；非线性下 `METHOD=AUTO` 按 TENDON 解释故拒绝），
  2D 倒拆法仍显式拒绝。默认不写此二键时既有路径逐位不变。
- `*STAGE_BOUNDARY`：指定阶段新增支座约束。
- `*STAGE_UNBOUNDARY`：指定阶段移除支座约束。
- `*STAGE_CREEP`：指定阶段徐变参数。
- `*STAGE_SHRINKAGE`：指定阶段收缩应变。
- `*STAGE_TEMP_PROFILE`：指定阶段温度梯度。
- `*CREEP_CURVE` / `*SHRINKAGE_CURVE`：定义徐变系数、收缩应变随龄期变化的插值曲线。
- `*STAGE_UNLOAD`：移除指定节点荷载或单元均布荷载。
- `*STAGE_TARGET`：正装-倒拆迭代的目标响应。
- `*STAGE_CONTROL`：指定用于迭代调整的阶段和预应力序号。
- `*STAGE_CONSTRAINT`：不等式约束，支持 `DISP/REACTION/FORCE/STRESS`。
- `*CAMBER`：指定需要计算预拱度的节点和自由度。
- `*FEEDBACK`：指定实测响应，用于反馈修正。

**循环退化（opt-in，`*STAGE ... FATIGUE=1` + `*FATIGUE2D`，第五十八次）**：
阶段行可加 `FATIGUE=1`（只接受 0/1，缺省 0）开启该阶段的疲劳循环退化；
同文件必须写一段 `*FATIGUE2D`：

```text
*FATIGUE2D
SNC=120e6 M=3.0 NC=2e6 DSD=60e6 ND=16e6 M2=5.0 DSL=40e6
ELEM=3 DSIG=120e6 N=1e6
ELEM=3 DSIG=60e6 N=4e6
```

- 不带 `ELEM` 的行是**全局 S-N 参数**（全段只能一条）：`SNC`=Δσ_C（Pa）、
  `M`=第一段斜率、`NC`=对应 Δσ_C 的循环数（缺省 2e6）；`DSD`/`ND`/`M2`
  必须同时给出（0<DSD≤SNC，ND 与 NC·(SNC/DSD)^M 相对差≤1e-3）；
  `DSL`=疲劳截止限（0<DSL≤DSD 或 SNC）。Δσ≥Δσ_D 用
  `N=NC·(Δσ_C/Δσ)^M`，Δσ_L≤Δσ<Δσ_D 用 `N=ND·(Δσ_D/Δσ)^M2`，
  Δσ<Δσ_L 为无限寿命（该档不计损伤）。
- 带 `ELEM` 的行是**应力谱档**：`ELEM`=单元号（须存在，且在 FATIGUE=1
  阶段已激活）、`DSIG`=应力幅 Δσ（Pa，>0）、`N`=循环次数（>0）；同一单元
  可多行多档，`D=Σn/N`。
- 口径：对每个单元按全部档计 Miner 线性损伤 D，再 `E_eff=E·(1−D)` 折减该
  单元模量并重解本阶段；折减在后续阶段保持（不重复计 D）。累计 D≥1 拒绝
  （`E_eff` 非正）；谱档单元在 FATIGUE=1 阶段未激活、缺 S-N 参数/谱档、
  未知键/单元、多个阶段同时 `FATIGUE=1`、写了 `*FATIGUE2D` 而无
  `FATIGUE=1` 阶段都显式报错。
- 输出：`example_stage.exe --fatigue-detail` 写
  `<stem>.stage.fatigue.txt` 的 `[FATIGUE2D]` 段（逐单元
  `DAMAGE_STAGE` / `DAMAGE_TOTAL` / `E_BASE` / `E_EFF`；无疲劳阶段时写
  `ERROR=no_stage_fatigue`，不摆零值行）；C ABI
  `fem_eigen_c_solve_2d_stage` 同源写出。默认两处关键字都不写时 `.dat`
  读入、求解与输出逐位不变。**边界**：唯象刚度折减，不构成规范疲劳验算；
  Δσ 与 S-N 曲线由输入显式给出；单阶段 + 单条全局曲线；倒拆不消费。

预拱度结果包含：

```text
原始坐标
最终位移
预拱度
安装坐标/安装标高
```

非线性预拱度控制：

```powershell
example_stage --camber-iterate
```

程序通过迭代调整节点坐标，使安装坐标 + 最终位移趋于设计位置。

`*STAGE_TARGET` 支持：

```text
TYPE=DISP     默认，节点位移目标
TYPE=REACTION 支座反力目标
TYPE=FORCE    单元内力目标
TYPE=STRESS   单元应力目标
```

`FORCE/STRESS` 目标示例：

```text
*STAGE_TARGET
1 ELEM=1 COMPONENT=M END=1 VALUE=-100.0 TYPE=FORCE
1 ELEM=1 COMPONENT=TOP END=1 VALUE=1.0e6 TYPE=STRESS
```

每个目标可加权重：

```text
*STAGE_TARGET
1 NODE=2 DOF=1 VALUE=-0.0025 WEIGHT=2.0
```

当前支持多变量、多目标，程序采用有限差分 + Levenberg-Marquardt 最小二乘求解；控制变量可设置 `LOWER`、`UPPER`。

当前施工阶段求解采用正装分析框架：

1. 从空结构开始；
2. 每阶段激活/钝化单元；
3. 施加该阶段荷载；
4. 求解当前阶段结构；
5. 输出该阶段位移、内力、应力。

阶段节点荷载和单元均布荷载按正装顺序**累积**；施工临时荷载需要卸载时用
`*STAGE_UNLOAD`（按 `NODE/DOF` 移除节点荷载，或按 `ELEM` 移除单元均布荷载），
该段已实现，格式与校验见本节关键字表和「格式校验」一节。

施工阶段求解现在会继承上一阶段的：

- 单元弹性模量修正；
- 已施加的预应力等效荷载；
- 节点荷载和单元均布荷载；
- 支座约束变化。
- 非线性分析的位移初值。
- 非线性 cable/strut 的激活状态。

收缩时变曲线按阶段龄期计算**增量收缩应变**，即 `Δε_cs = ε_cs(t_i) − ε_cs(t_{i−1})`。

徐变时变曲线按阶段龄期计算**增量徐变系数**，并根据上一阶段轴力施加增量徐变等效荷载，当前为轴向徐变逐步积分。

梁单元还会根据上一阶段弯矩施加增量徐变弯曲等效荷载，因此轴向和弯曲徐变均已逐步积分。

规范模型：

```text
*CREEP_MODEL MODEL=CEB90 PHI0=2.0 T0=7.0 BETA_H=700.0 POWER=0.3
*SHRINKAGE_MODEL MODEL=CEB90 ECS_INF=3.0e-4 TS=7.0 ALPHA_DS=35.0 POWER=0.5
```

简化 CEB-FIP 1990 形式：

```text
φ(t,t0) = PHI0 · [(t−t0)/(BETA_H+t−t0)]^POWER
ε_cs(t,ts) = ECS_INF · [(t−ts)/(ALPHA_DS+t−ts)]^POWER
```

`*CREEP_MODEL MODEL=JTG3362` 给出 `RH` / `H`（理论厚度 mm）/ `FCM`（MPa）
时，`φ0=φRH·βF·βT0`、`βH` 按实际 RH 连续值、`εcs0=εS·βRH` 由
`code_loads.hpp` 的 JTG 3362-2018 附录 C.2.1 / C.1 连续拟合自动计算，
`PHI0`/`BETA_H`/`ECS_INF` 手写值优先。**注意此 `H` 是理论厚度 `h=2A/u`，
不是截面梁高**（梁高是截面几何里的另一个字段 `H`）：给定 `H` 后，内核
`creepCoefficientAt` 用它覆盖逐单元 `HTH`，全桥统一；不给 `H` 时内核才退到
逐单元 `HTH`。该链是**结构整体时变**口径，
与预应力损失 σl6 的「显式表值 + RH 代表值 55/80」口径隔离，不可混用。

```text
*CREEP_MODEL MODEL=JTG3362 T0=7.0 RH=75.0 H=320.7 FCM=40.0 TS=3.0 POWER=0.3
```

闭式锚点 benchmark 见 `tests/benchmark/creep_shrinkage_time_2d/`
（第 35 项 CTest，只读探针 `creep_probe_2d.exe`，独立 Python oracle 逐键核对
`φ0`/`βH`/`εcs0` 与逐龄期 `φ`/`εcs`/`βs`/`E_eff`）。

未激活节点暂按固定处理，避免零刚度自由度。

**2D 阶段分项预应力损失明细（第二十五次 opt-in，第 36 项 CTest）**：
`example_stage.exe <file>.dat --stage-loss-detail` 在常规施工阶段结果之外
另写 `<file>.stage.loss.txt`：

```text
[PRESTRESSLOSS2D]
NPRESTRESS=1 BASIS=2d_stage
STAGE1 P1 SIGMA_CON=1395000000 SL1=... SL2=... SL3=... SL4=... SL5=... SL6=... SPE=... RATIO=...
```

段名与非阶段段相同，但头行 `BASIS=2d_stage`、行首 `STAGE<n> P<id>`，字段
顺序、单位（Pa / 无量纲）、12 位有效数字与 3D `stage prestress loss` 段
完全一致；只收录 `LOSSREF` 阶段束，只给 `LOSS=` 的束不摆零值行。没有
LOSSREF 束时写 `ERROR=no_lossref_stage_prestress`。**默认不写该文件**，
不带开关时命令行、`.result` / `_stages.txt` 与既有冻结证据逐位不变；
非阶段 `example_mixed.exe --loss-detail` 的 `<file>.loss.txt`
（`BASIS=2d_global`）与本文件严格隔离、互不混行。
闭式锚点 benchmark 见 `tests/benchmark/stage_loss_2d/`（第 36 项 CTest，
独立 Python oracle、冻结证据、正负例、2D/3D 同参同值）。

**2D 阶段有效预加力明细（第二十七次 opt-in，同属第 36 项 CTest）**：
`example_stage.exe <file>.dat --stage-prestress-force` 另写
`<file>.stage.force.txt`：

```text
[PRESTRESSFORCE2D]
NPRESTRESS=3 BASIS=2d_stage
STAGE1 P1 SIGMA_CON=0 P=1200000 LOSS=0.8 PE=960000
STAGE1 P2 SIGMA_CON=1395000000 P=800000 LOSS=0.820782595059 PE=656626.076047
STAGE2 P1 SIGMA_CON=0 P=600000 LOSS=0.95 PE=570000
```

字段：`SIGMA_CON` 张拉控制应力（Pa）、`P` 张拉控制力（N）、`LOSS` 有效预应力
系数（`LOSS=` 原值或 `LOSSREF` 解析出的 `σpe/σcon`，无量纲）、
`PE = P·LOSS`（N）。组织键 `(阶段号, 束号)` 与 3D `stage prestress force` 段
一致，**2D 的 `PE=` 即 3D 的 `Pe=`，同参同值**；数值唯一来源是
`processPrestress` 里那一次 `Pe = ps.P * loss`，本段只落结果、不重算。
只给 `LOSS=` 的束未登记控制应力，`SIGMA_CON` 记 0（不拿 `P/Ap` 反造）；
不输出 `PE/SIGMA_CON` 这类量纲不成立的比值（力/应力 = m²）。没有阶段束时写
`ERROR=no_stage_prestress`，不摆零值行。**默认不写该文件**，与
`--stage-loss-detail` 的两个开关互不依赖、互不覆盖；既有 `.result` /
`_stages.txt` / `.stage.loss.txt` 逐位不变。

**2D 阶段预应力龄期演化状态（第四十二批 opt-in）**：当模型启用
`STAGEEVOL=1` 时，`example_stage.exe <file>.dat --stage-prestress-state`
另写 `<file>.stage.state.txt`；默认不传该开关不写文件。

```text
[PRESTRESSSTATE2D]
NSTATE=2 BASIS=2d_stage
NOTE=2D 施工阶段 STAGEEVOL=1 预应力龄期演化状态（只读结果段）；...
STAGE1 T1 P1 SIGMA_CON=1395000000 T0=7 T=7 P=1000000 LOSS=1 PE=1000000 SPE=1395000000 SL6=0
STAGE2 T1 P1 SIGMA_CON=1395000000 T0=7 T=100 P=1000000 LOSS=0.944836520574 PE=944836.520574 SPE=1318046946.2 SL6=76953053.7986
```

行首 `STAGE<n>` 是当前阶段，`T<t0阶段> P<出线束号>` 是首次张拉时的稳定
束键（后续阶段不重复编号为 T2），`T0` 为首次张拉龄期、`T` 为当前阶段龄期，
`LOSS` 为当前有效比、`PE=P·LOSS`、`SPE`/`SL6` 为当前龄期分项结果。本段只由
阶段求解器已算出的 `StageResult::prestressStates` 写出，不重新求解；没有
演化束时写 `ERROR=no_stage_evolve_state`，不造零值。它补充的是逐阶段当前
状态，不替代 `[PRESTRESSFORCE2D]` 的张拉阶段即时记录。生命周期放张期间
行末追加可选 `ACTIVE=0`（缺省视为 `1`）；此时 `LOSS/PE/SPE/SL6` 仍是按当前
`TIME` 算出的理论龄期状态，只表示该阶段不向结构施加预应力增量荷载。

**2D 阶段预应力龄期演化状态（第四十二批 opt-in）**：当模型启用
`STAGEEVOL=1` 时，`example_stage.exe <file>.dat --stage-prestress-state`
另写 `<file>.stage.state.txt`；默认不传该开关不写文件。

```text
[PRESTRESSSTATE2D]
NSTATE=2 BASIS=2d_stage
NOTE=2D 施工阶段 STAGEEVOL=1 预应力龄期演化状态（只读结果段）；...
STAGE1 T1 P1 SIGMA_CON=1395000000 T0=7 T=7 P=1000000 LOSS=1 PE=1000000 SPE=1395000000 SL6=0
STAGE2 T1 P1 SIGMA_CON=1395000000 T0=7 T=100 P=1000000 LOSS=0.944836520574 PE=944836.520574 SPE=1318046946.2 SL6=76953053.7986
```

行首 `STAGE<n>` 是当前阶段，`T<t0阶段> P<出线束号>` 是首次张拉时的稳定
束键（后续阶段不重复编号为 T2），`T0` 为首次张拉龄期、`T` 为当前阶段龄期，
`LOSS` 为当前有效比、`PE=P·LOSS`、`SPE`/`SL6` 为当前龄期分项结果。本段只由
阶段求解器已算出的 `StageResult::prestressStates` 写出，不重新求解；没有
演化束时写 `ERROR=no_stage_evolve_state`，不造零值。它补充的是逐阶段当前
状态，不替代 `[PRESTRESSFORCE2D]` 的张拉阶段即时记录。生命周期放张期间
行末追加可选 `ACTIVE=0`（缺省视为 `1`）；此时 `LOSS/PE/SPE/SL6` 仍是按当前
`TIME` 算出的理论龄期状态，只表示该阶段不向结构施加预应力增量荷载。

倒拆分析现在按施工逆序移除荷载、反向激活/钝化单元，并以非线性求解器继承上一倒拆步位移和 cable/strut 状态。线性模型下可得到倒拆状态；非线性模型下为增量反演近似。

---

### 7.14 `*RELEASE` —— 梁端释放（铰 / 剪力 / 轴力释放）

```text
*RELEASE
5  I M          ! 单元5 的 i 端释放弯矩（铰接）
8  2 M          ! 单元8 的 j 端释放弯矩
12 1 M V        ! 单元12 的 i 端释放弯矩 + 剪力（只传轴力）
```

每行：`<单元号> <端 1/I|2/J> <类型 N/V/M> [<类型>...]`。

| 类型 | 含义 | 释放的局部自由度 |
|---|---|---|
| `N` | 轴力释放 | 轴向 u |
| `V` | 剪力释放 | 横向 v |
| `M` | 弯矩释放（铰） | 转角 θ |

说明：

- 仅对 `BEAM` 单元有效；实现方式为静态凝聚（把被释放自由度的单元刚度消去，该端内力强制为 0）。
- 典型用途：连续梁中间铰、挂孔、铰接墩——铰节点两侧单元转角各自独立、弯矩为 0，剪力/轴力连续传递。
- 释放端若为自由转角（无其它单元贡献），求解时会自动约束零刚度转角自由度。
- 与 `*ANALYSIS TYPE=NONLINEAR`（方案 C）可同时使用：BEAM/RIGID 在**局部坐标系**先把一阶几何刚度并入切线，再做静态凝聚；释放端内力强制为 0，切线与内力共轭。无释放单元走原来的装配代码，数值逐位不变。
- 凝聚按**完整 6 个全局自由度**投影（`Tc` 为 nf×6），被释放自由度对应的行列为零。斜梁同样成立；梁单元内力输出仍按凝聚前的局部线性刚度反算（与方案 C 既有梁内力口径一致）。

---

## 8. 自动自重

- 每个单元的**线质量** = `DENS × A + ADDMASS`（kg/m）。
- 自动自重荷载 = 线质量 × `|g|`，方向沿 `*GRAVITY` 指定的重力方向。
- `ADDMASS` 既参与静力自重，也保存在单元对象里（`Element.addmass`），供后续动力分析使用。

---

## 9. 完整示例（100m 拱桥）

```text
# Bridge finite element model (new format)
*TITLE
100m Arch Bridge

! Element types
*ET
1 BEAM
2 TRUSS

! Materials
*MP
1 E=206000000000 DENS=7850

! Real constants
*R
1 A=0.08  I=0.02  WT=0.04 WB=0.04 ADDMASS=456.98
2 A=0.06  I=0.015 WT=0.03 WB=0.03
3 A=0.001  ADDMASS=4.98

! Nodes: main girder (deck) 1..21, x = 0..100 equally spaced
*NODE
1 0.0 0.0
21 100.0 0.0
*FILL 1 21

! Nodes: arch rib 101..109 (parabola, listed explicitly)
*NODE
101 10 7.2
102 20 12.8
103 30 16.8
104 40 19.2
105 50 20
106 60 19.2
107 70 16.8
108 80 12.8
109 90 7.2

! Elements: main girder 1..20
*TYPE,1
*MAT,1
*REAL,1
*DO I 1 20
*EN,I,I,I+1
*ENDDO

! Elements: arch rib 101..110 (chain 1-101-102-...-109-21)
*TYPE,1
*MAT,1
*REAL,2
*EN,101,1,101
*DO I 102 109
*EN,I,I-1,I
*ENDDO
*EN,110,109,21

! Elements: hangers 201..209
*TYPE,2
*MAT,1
*REAL,3
*DO I 101 109
*EN,I+100,2*I-199,I
*ENDDO

*BOUNDARY
1 1-3 0.0
21 2-3 0.0

*GRAVITY
0 -9.81

*END
```

---

## 10. 校验规则

- `*FILL`：`a < b`，且端点节点必须已定义。
- `*DO`：`step ≠ 0`，方向一致，且必须有匹配的 `*ENDDO`。
- `*ANALYSIS`：`TYPE` 只能为 `LINEAR` 或 `NONLINEAR`；`TOL > 0`；`MAXITER ≥ 1`。
- `*CABLE_LENGTH2D`（`LENGTH2D=1` 时）：`TOLT > 0`、`MAXLENITER ≥ 1`；每条目标行引用的单元必须已定义且类型为 `CABLE`，其 `EA > 0`（材料 `E` 与实常数 `A` 均为正）、几何弦长 `L > 0`、目标索力 `T* > 0`（单位 N）；`Lu` 由内核迭代求出，不要求输入。未开启或缺段时不校验、不摆空表。
- `*CABLE_OPT2D`（`OPT2D=1` 时）：`0 < TMIN < TMAX`（`TMIN` / `TMAX` 必填，缺一写 `ERROR=missing_tension_bounds`）、`TOL > 0`、`MAXITER ≥ 1`、`IRLS ≥ 1`、`ROUNDTOL > 0`；每条索行引用的单元必须已定义且类型为 `CABLE`、名义初值 `T0 > 0`；每条 `M` 行引用的单元必须已定义且类型为 `BEAM`，`end` 只能为 `1` 或 `2`；未开启或缺段时不校验、不摆空表。
- `*PRESTRESS`：`P > 0`、`LOSS > 0`、`EPS > 0`；`ELEM` 必须按顺序连续且均为 `BEAM`；
  `METHOD=TENDON` 或 `AUTO` 在非线性分析下还需要 `APS/AP > 0`。
- `*INFLUENCE`：`DISP/REACTION` 需要 `node dof`；`FORCE/STRESS` 需要 `elem component end`。
- `*LANE_LOAD`：`NODES` 不能为空；`DIR` 只能为 `GX` 或 `GY`；`METHOD` 只能为 `LINEAR` 或 `NONLINEAR`。
- `*CE`：每个方程至少一个自由度项；`dof` 只能为 `1~3`；`*CE_PARAMETER PENALTY > 0`。
- `*CREEP`：`PHI ≥ 0`，`CHI > 0`；`*SHRINKAGE` 需要 `ECS`。
- `*TEMP_PROFILE` / `*STAGE_TEMP_PROFILE`：全部数值有限、`A > 0`、`H ≥ 0`；`B` 若指定则不能小于 `A`；
  显式单元必须存在且为 `BEAM`；梁高需由 `H` 或实常数 `H` 提供；3D 阶段模型禁止顶层 `*TEMP_PROFILE`（2D 顶层段在阶段模型中忽略）。
- `*TEMP_SECTION`：`REAL号 > 0`，`z/width` 有限且宽度非负；积分时检查从 `z=0` 到 `z=H`、
  `z` 单调不减且至少一个正区间。
- `*STAGE`：阶段号必须存在；`ACTIVE/DEACTIVE` 引用的单元必须已定义；`*STAGE_LOAD` 需要 `NODE/DOF/VALUE`；
  `*STAGE_PRESTRESS` 需要 `ELEM/P`；`*STAGE_BOUNDARY/UNBOUNDARY` 需要 `NODE/DOF`；
  `*STAGE_CREEP` 需要 `PHI`，`*STAGE_SHRINKAGE` 需要 `ECS`；
  `*STAGE_TEMP_PROFILE` 与顶层采用同一套温度梯度校验；
  `*CREEP_CURVE` / `*SHRINKAGE_CURVE` 每行需要 `time value`；
  `*STAGE_UNLOAD` 需要 `NODE/DOF` 或 `ELEM`；
  `*STAGE_TARGET` 需要 `NODE/DOF/VALUE`，`*STAGE_CONTROL` 需要 `STAGE/PRESTRESS`。
- `*EN`：使用前必须先激活 `*TYPE/*MAT/*REAL`；引用的类型/材料/实常数必须已声明。
- 梁单元必须有实常数 `I`；`TRUSS`/`CABLE`/`STRUT` 单元必须有实常数 `A`。
- `CABLE`/`STRUT` 的初应变 `ISTRN` 为可选项，缺省为 `0`。
- 区间 `a-b` 必须满足 `a ≤ b`。
- 节点号、单元号不能重复（重复会报错或产生歧义）。

---

## 11. 旧格式兼容

旧的内联写法仍然支持：

```text
*ELEMENT, TYPE=BEAM, E=200e9, A=0.01, I=1e-4, WT=1e-4, WB=1e-4
1 1 2
```

以及旧式的 `*SELF_WEIGHT`、`*TEMPERATURE`（值在下一行）等关键字均可继续使用。
