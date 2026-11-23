# 第 45 项 CTest：共转列式无应力曲率（B5 ①A）

## 范围

只验证 **共转列式（几何非线性）** 的 `K0Y=/K0Z=`；线性链仍由第 37 项
`unstressed_curvature_3d` 守卫。两者共用同一份 `*EN` 输入与同一套符号：
`f_eq(θy1)=−EIy·κ0y`、`f_eq(θy2)=+EIy·κ0y`（θz 同式）。χφ 第一版按
「总 χφ 同源」处理：`Eeff=E/(1+χφ)` 同时进入刚度和 κ0 固端矩，
龄期增量 `dphi` 与 κ0 的耦合不在本项范围。

## 力学锚点

常曲率悬臂在零外荷载下自平衡成圆弧（`M=EI(κ−κ0)=0` ⇒ `κ=κ0`）：

```text
θ = κ·L,   x_tip = sin(θ)/κ,   y_tip = (1−cos(θ))/κ
κ = κ0 + M/(Eeff·Iz)          （仅端弯矩工况）
```

大转动算例取 `κ0·L=0.5 rad`，不能用小挠度 `κ0L²/2` 冒充。
单个共转梁单元是三次位移插值，**不能精确复现圆弧**（实测平动偏约 1%），
故大转动算例用 10 单元离散，平动容差 `rtol=5e-3`；转角是节点自由度，
仍按 `1e-9` 严格核对。

## 算例

| 算例 | 内容 | 锚点 |
|---|---|---|
| `ccr01_free_k0` | 10 单元、κ0=0.05、L=10，零荷载 | θ=0.5、圆弧 x/y（平动 rtol 5e-3）、端矩零 |
| `ccr02_free_k0_chi` | 同上 + CHI=0.8/PHI=1.0 | Eeff 消去，位移与 01 一致 |
| `ccr03_moment_k0_chi` | 10 单元、κ0=0.01 + 端弯矩，CHI=0.8 | κ=κ0+M/(Eeff·Iz)=0.03（θ=0.3） |
| `ccr04_small_k0` | 单单元、κ0=0.001，同 CB3D24 几何 | 小转角与线性/ANSYS BEAM4 同量级 |
| `ccr05_base` | κ0=0，零荷载 | 位移/内力全零 |
| `ccr06_bad_truss` | TRUSS 给 K0Z | 硬负例：显式拒绝 |

## 复现

```bash
python build_reference.py --bin <build_dir> --cases ./cases --reference ./reference
python compare_curvature_cr_3d.py --bin <build_dir> --cases ./cases --reference ./reference
```

`curvature_cr_probe.exe` 只读 `.dat` 并输出含转角的全 6 DOF + 梁端内力，
力学完全复用 `solveModel3DStagesNonlinear()`，不新增单元公式。

## 如实边界

* 未接真实制造参数（κ0 仍由设计/制造给定，不反算）；
* 未做全桥 `My` 的 ANSYS 非线性对拍（BEAM4 无 NLGEOM，BEAM188 为
  Timoshenko 单元；小转角锚点借用 CB3D24 的 BEAM4 对拍链）；
* 未研究龄期增量 `dphi` 与 κ0 固端矩的松弛耦合；
* 能力矩阵 `3D=P` 不因本项升格。
