#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 47 项 CTest：3D Timoshenko 剪切变形梁 opt-in（默认零污染）。

独立闭式锚点：等截面悬臂 + 端部横向力，单单元节点解精确为
    d = P*L^3/(3*E*Iz) + P*L/(kappa*G*AsY)
默认不带 SHEAR3D 时仍为 Euler-Bernoulli 解，既有结果逐位不变。
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def check(ok: bool, name: str) -> bool:
    print(("ok   " if ok else "FAIL ") + f"[{name}]")
    return bool(ok)


def close(a: float, b: float, rtol: float = 1e-9, atol: float = 0.0) -> bool:
    return math.isfinite(a) and math.isfinite(b) and math.isclose(
        a, b, rel_tol=rtol, abs_tol=atol)


def run_report(exe: Path, dat: Path, tmp: Path, detail: bool = True):
    work = tmp / dat.stem
    work.mkdir(parents=True, exist_ok=True)
    local_dat = work / dat.name
    shutil.copyfile(dat, local_dat)
    cmd = [str(exe), str(local_dat)]
    if detail:
        cmd.append("--shear3d-detail")
    p = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                       errors="replace")
    report = local_dat.with_suffix(".report.txt")
    shear = local_dat.with_suffix(".shear3d.txt")
    return p, (report.read_text(encoding="utf-8", errors="replace")
               if report.exists() else ""), (
                   shear.read_text(encoding="utf-8", errors="replace")
                   if shear.exists() else "")


def node2_uy(report: str) -> float:
    lines = report.splitlines()
    in_disp = False
    for line in lines:
        s = line.strip()
        if s.startswith("节点位移"):
            in_disp = True
            continue
        if not in_disp:
            continue
        if s.startswith("单元内力"):
            break
        parts = s.split()
        if len(parts) >= 3 and parts[0] == "2":
            return float(parts[2])
    raise AssertionError("报告缺少节点 2 的 UY 位移")


def kv(text: str, key: str) -> float:
    for tok in text.split():
        if tok.startswith(key + "="):
            return float(tok[len(key) + 1:])
    raise AssertionError(f"缺少键 {key}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--cases", required=True)
    ap.add_argument("--reference", required=True)
    a = ap.parse_args()

    exe = Path(a.bin) / "example_3d_report.exe"
    cases = Path(a.cases)
    ref = json.loads((Path(a.reference) / "cantilever.json").read_text(
        encoding="utf-8"))
    root = Path(__file__).parents[3]
    results = []
    C = lambda ok, name: results.append(check(ok, name))

    C(exe.exists(), "当前二进制 example_3d_report.exe 在场")
    if not all(results):
        return 1

    rtol = float(ref.get("rtol", 1e-10))
    with tempfile.TemporaryDirectory(prefix="timoshenko3d_") as td:
        tmp = Path(td)

        p, rep_eb, sh_eb = run_report(exe, cases / "cantilever_eb.dat", tmp)
        C(p.returncode == 0, "默认算例求解成功")
        C(close(node2_uy(rep_eb), -float(ref["tip_deflection_eb"]), rtol),
          "默认解 = Euler-Bernoulli 闭式")
        C("[SHEAR3D]" in sh_eb and "ERROR=shear3d_disabled" in sh_eb,
          "默认报告显式 ERROR=shear3d_disabled")
        C("PHIY=" not in sh_eb, "默认报告不摆零剪切参数")

        p, rep_t, sh_t = run_report(exe, cases / "cantilever_timo.dat", tmp)
        C(p.returncode == 0, "SHEAR3D 算例求解成功")
        C(close(node2_uy(rep_t), -float(ref["tip_deflection_timoshenko"]), rtol),
          "Timoshenko 解 = EB + PL/(kappa*G*As) 闭式")
        C(abs(node2_uy(rep_t)) > abs(node2_uy(rep_eb)),
          "剪切柔度使挠度增大（方向正确）")
        C("NELEM=1" in sh_t, "剪切明细 NELEM=1")
        C(close(kv(sh_t, "ASY"), float(ref["AsY"]), rtol), "ASY 逐值命中")
        C(close(kv(sh_t, "ASZ"), float(ref["AsZ"]), rtol), "ASZ 逐值命中")
        C(close(kv(sh_t, "PHIY"), float(ref["phiY"]), 1e-9), "PHIY 逐值命中")
        C(close(kv(sh_t, "PHIZ"), float(ref["phiZ"]), 1e-9), "PHIZ 逐值命中")

        for name in ("cantilever_kfactor.dat", "cantilever_inline.dat"):
            p, rep_k, sh_k = run_report(exe, cases / name, tmp)
            C(p.returncode == 0, f"{name} 求解成功")
            C(close(node2_uy(rep_k), node2_uy(rep_t), 1e-10),
              f"{name} 与 ASY/ASZ 写法逐值一致")
            C("NELEM=1" in sh_k, f"{name} 明细段在场")

        negatives = {
            "bad_missing.dat": "缺少 Y 有效剪切面积",
            "bad_nonbeam.dat": "SHEAR3D 只支持 BEAM 单元",
            "bad_negative.dat": "必须是正的有限数",
        }
        for name, fragment in negatives.items():
            p, _, _ = run_report(exe, cases / name, tmp, detail=False)
            C(p.returncode != 0 and fragment in (p.stderr + p.stdout),
              f"{name} 硬负例显式拒绝")

    h3 = "".join((root / "include" / "fem" / n).read_text(encoding="utf-8", errors="replace")
                 for n in ("fem_3d.hpp", "fem_3d_model.hpp", "fem_3d_solve.hpp",
                           "fem_3d_modal.hpp", "fem_3d_stages.hpp",
                           "fem_3d_live.hpp", "fem_3d_input.hpp"))  # 2026-12-28 拆分后聚合读
    nl = "".join((root / "include" / "fem" / n).read_text(encoding="utf-8", errors="replace")
                 for n in ("fem_3d_nl.hpp", "fem_3d_nl_cr.hpp",
                           "fem_3d_nl_solve.hpp", "fem_3d_nl_sensitivity.hpp",
                           "fem_3d_nl_bridge.hpp", "fem_3d_nl_decon.hpp"))  # 2026-12-28 拆分后聚合读
    rep = (root / "examples" / "example_3d_report.cpp").read_text(
        encoding="utf-8", errors="replace")
    cml = (root / "CMakeLists.txt").read_text(encoding="utf-8", errors="replace")
    C("bool shear3d = false" in h3, "源码契约：默认 false")
    C("validateShear3DModel" in h3 and "validateShear3DModel" in nl,
      "源码契约：线性/共转链同源校验")
    C("beam3DTimoshenkoLocalStiffness" in h3, "源码契约：独立 Timoshenko 刚度函数")
    C("beam3DTimoshenkoMassMatrix3D" in h3, "源码契约：ρA/ρI 质量矩阵")
    C("--shear3d-detail" in rep, "源码契约：明细段 opt-in 输出")
    C("timoshenko_3d_benchmark" in cml, "源码契约：CTest 已登记")

    ok = all(results)
    print("\n" + "=" * 72)
    print(f"timoshenko_3d_benchmark: {sum(results)}/{len(results)} "
          f"{'PASS' if ok else 'FAIL'}")
    print("=" * 72)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
