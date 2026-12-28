#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 45 项 CTest：共转列式无应力曲率 benchmark（B5 ①A，opt-in 输入）。

离线（不需要 ANSYS）：
  * 冻结证据 sha256 + 当前二进制逐字节重放；
  * 大转动常曲率圆弧闭式 oracle（含 κ0=0.05 / κ0L=0.5 rad）；
  * χφ 同源：自由弯曲自平衡时 Eeff 消去，加 χφ 前后位移逐位一致；
  * κ0 + 端弯矩：κ=κ0+M/(Eeff·Iz)，验证 χφ 真进入刚度；
  * κ0=0 零污染、非 BEAM 给 K0 显式拒绝、源码契约守卫。
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_reference import (  # noqa: E402
    NEGATIVE, NORMAL, expected, parse_probe, run_probe, sha256,
)

RESULTS: list[tuple[bool, str, str]] = []
FE_ROOT = HERE.parents[2]


def check(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((bool(ok), name, detail))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  {detail}" if detail else ""))


def close(a: float, b: float, rel: float = 1e-6, abs_: float = 1e-8) -> bool:
    return math.isclose(a, b, rel_tol=rel, abs_tol=abs_)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--cases", required=True)
    ap.add_argument("--reference", required=True)
    args = ap.parse_args()
    bin_dir, cases, ref = Path(args.bin), Path(args.cases), Path(args.reference)
    doc = json.loads((ref / "curvature_cr_3d.json").read_text(encoding="utf-8"))

    got_by_stem: dict[str, dict] = {}
    for name, want in doc["frozen_sha256"].items():
        p = ref / name
        check(f"冻结证据存在：{name}", p.exists())
        if p.exists():
            check(f"冻结哈希未漂移：{name}", sha256(p) == want)

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for stem in NORMAL:
            out = tmp / f"{stem}.txt"
            cp = run_probe(bin_dir, cases / f"{stem}.dat", out)
            check(f"{stem} 探针成功", cp.returncode == 0, cp.stderr.strip()[:100])
            if cp.returncode != 0:
                continue
            check(f"{stem} 逐字节复现冻结证据",
                  out.read_bytes() == (ref / f"{stem}.txt").read_bytes())
            got = parse_probe(out.read_text(encoding="utf-8"))
            got_by_stem[stem] = got
            check(f"{stem} 收敛", got["converged"])
            exp = expected(stem)
            tip = exp["tip"]
            for dof in exp["dofs"]:
                want = exp["disp"][tip][dof]
                val = got["disp"].get(tip, {}).get(dof, 0.0)
                rtol = 1e-9 if dof == 6 else exp["tol"]
                check(f"{stem} 自由端 DOF{dof} = 闭式圆弧", close(val, want, rtol),
                      f"want={want:.9g} got={val:.9g} rtol={rtol:g}")
            mz = got["beam"].get((1, 1), [0.0]*6)[5]
            check(f"{stem} i端 Mz = M", close(mz, exp["end_moment"], 1e-6, 1e-6),
                  f"want={exp['end_moment']:.9g} got={mz:.9g}")

    # χφ 同源：自由弯曲自平衡时 Eeff 消去，两种 χφ 的位移一致。
    a = got_by_stem.get("ccr01_free_k0", {}).get("disp", {}).get(11, {})
    b = got_by_stem.get("ccr02_free_k0_chi", {}).get("disp", {}).get(11, {})
    if a and b:
        check("自由弯曲 κ 与 χφ 无关（Eeff 消去）",
              all(close(a.get(d, 0.0), b.get(d, 0.0), 1e-9, 1e-10) for d in (1, 2, 6)),
              f"无χφ={a} 有χφ={b}")

    # 端弯矩工况必须真正用到 χφ：若忽略 χφ，κ 会从 0.03 掉到 0.0211。
    c = got_by_stem.get("ccr03_moment_k0_chi", {}).get("disp", {}).get(11, {})
    check("端弯矩工况 χφ 折减生效（θ≈0.3 而非 0.211）",
          bool(c) and close(c.get(6, 0.0), 0.3, 1e-5, 1e-7),
          f"θ={c.get(6, '—')}")

    # κ0=0 零污染：无荷载时全零。
    z = got_by_stem.get("ccr05_base", {})
    vals = list(z.get("disp", {}).get(2, {}).values()) + [
        v for kv in z.get("beam", {}).values() for v in kv]
    check("κ0=0 基线位移与端内力全零", bool(vals) and all(abs(v) < 1e-10 for v in vals))

    # 硬负例：非 BEAM 给 K0 显式拒绝。
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "bad.txt"
        cp = run_probe(bin_dir, cases / f"{NEGATIVE}.dat", out)
        check("TRUSS 给 K0Z 显式拒绝", cp.returncode != 0
              and ("只支持 BEAM" in cp.stderr or "BEAM" in cp.stderr),
              cp.stderr.strip()[:100])

    # 源码契约：共转链确实读取 K0，且只靠 Eeff 承担 χφ。
    hpp = "".join((FE_ROOT / "include" / "fem" / n).read_text(encoding="utf-8")
                  for n in ("fem_3d_nl.hpp", "fem_3d_nl_cr.hpp",
                            "fem_3d_nl_solve.hpp", "fem_3d_nl_sensitivity.hpp",
                            "fem_3d_nl_bridge.hpp", "fem_3d_nl_decon.hpp"))  # 2026-12-28 拆分后聚合读
    check("CRElemData 增 k0y/k0z", "double k0y = 0.0, k0z = 0.0;" in hpp)
    check("crMakeElemData 从 Element3D 拷贝 κ0", "d.k0z = e.k0z;" in hpp)
    check("共转局部力加 κ0 固端矩", "ed.Eeff * ed.Iz * ed.k0z" in hpp)
    check("κ0 与材料非线性组合显式拒绝",
          "无应力曲率 K0 与材料非线性纤维梁组合" in hpp)

    bad = [r for r in RESULTS if not r[0]]
    print(f"\n共转曲率基准：{len(RESULTS) - len(bad)}/{len(RESULTS)} 通过")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
