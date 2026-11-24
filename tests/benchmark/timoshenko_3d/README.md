# 第 47 项：3D Timoshenko 剪切变形梁（B3）

默认 `.dat` 不含 `*SHEAR3D` 时，3D 梁仍走 Euler-Bernoulli，既有冻结结果
逐位不变；`*SHEAR3D ENABLE=1`（或 `*SHEAR3D=1`）才启用剪切变形。

## 独立闭式锚点

等截面悬臂、端部横向力、单单元节点位移精确解：

```
d = P·L³/(3·E·Iz) + P·L/(κ·G·AsY)
  = Euler-Bernoulli 挠度 + 剪切挠度
```

本算例取 `L=2 m, E=3e10 Pa, G=1.25e10 Pa, A=0.18 m², Iz=0.0054 m⁴,
κ=5/6, AsY=AsZ=0.15 m², P=1000 N`：

| 口径 | 端部挠度 |
|---|---|
| EB（默认） | 1.6460905e-05 m |
| Timoshenko（opt-in） | 1.7527572e-05 m |
| 剪切增量 | 1.0666667e-06 m |

对应 `PHIZ=12·E·Iz/(G·AsY·L²)=0.2592`，`PHIY=0.0648`。

## 覆盖

- `cantilever_eb.dat`：带 ASY/ASZ 但**不带**开关，验证默认零污染。
- `cantilever_timo.dat`：显式 ASY/ASZ，验证闭式与明细段。
- `cantilever_kfactor.dat` / `cantilever_inline.dat`：K 修正系数与
  `*SHEAR3D=1` 简写两种写法逐值一致。
- `bad_missing.dat` / `bad_nonbeam.dat` / `bad_negative.dat`：硬负例显式拒绝。
- 源码契约：线性装配与共转链共用 `validateShear3DModel`；
  `beam3DTimoshenkoMassMatrix3D` 提供 ρA/ρI 线性一致质量；
  `example_3d_report --shear3d-detail` 默认不写。

不跑 ANSYS；闭式解为独立 oracle。ANSYS BEAM188 真对拍登记在
BridgeStudio `cases/CB3D32_timoshenko/`，档位仍按 P 管理，不升 Y。
