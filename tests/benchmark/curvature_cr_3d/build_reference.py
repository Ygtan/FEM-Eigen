#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""共转列式无应力曲率 benchmark：闭式 oracle 与冻结证据生成。

力学锚点（大转动常曲率悬臂，零外荷载或仅端弯矩）：
    κ   = κ0 (+ M/(Eeff·Iz)，若有端弯矩)
    θ   = κ·L
    x_t = sin(θ)/κ,  y_t = (1−cos(θ))/κ
    U1 = x_t − L,  U2 = y_t,  U6 = θ
    Eeff = E/(1+χφ)（与线性链同源）
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
FE_ROOT = HERE.parents[2]

NORMAL = ("ccr01_free_k0", "ccr02_free_k0_chi", "ccr03_moment_k0_chi",
          "ccr04_small_k0", "ccr05_base")
NEGATIVE = "ccr06_bad_truss"

# 与 cases/*.dat 一一对应；常数不反算、不查表。
PARAMS = {
    "ccr01_free_k0":      dict(L=10.0, k0=0.05,  E=3.45e10, chi=0.0, phi=0.0, M=0.0,
                               tip=11, tol=5e-3, dofs=(1, 2, 6)),
    "ccr02_free_k0_chi":  dict(L=10.0, k0=0.05,  E=3.45e10, chi=0.8, phi=1.0, M=0.0,
                               tip=11, tol=5e-3, dofs=(1, 2, 6)),
    "ccr03_moment_k0_chi":dict(L=10.0, k0=0.01,  E=2.0e6,   chi=0.8, phi=1.0,
                               M=2.0e6 / 1.8 * 0.02, tip=11, tol=5e-3,
                               dofs=(1, 2, 6)),
    "ccr04_small_k0":     dict(L=10.0, k0=0.001, E=3.45e10, chi=0.0, phi=0.0, M=0.0,
                               tip=2, tol=2e-5, dofs=(2, 6)),
    "ccr05_base":         dict(L=10.0, k0=0.0,   E=3.45e10, chi=0.0, phi=0.0, M=0.0,
                               tip=2, tol=1e-9, dofs=(1, 2, 6)),
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def expected(stem: str) -> dict:
    p = PARAMS[stem]
    L, k0, E, chi, phi, M, tip, tol, dofs = (p[k] for k in
                             ("L", "k0", "E", "chi", "phi", "M", "tip", "tol", "dofs"))
    Eeff = E / (1.0 + chi * phi)
    k = k0 + M / Eeff                     # Iz=1 m^4，端弯矩只改常曲率
    if abs(k) < 1e-14:
        disp = {tip: {1: 0.0, 2: 0.0, 6: 0.0}}
    else:
        th = k * L
        disp = {tip: {1: math.sin(th) / k - L,
                      2: (1.0 - math.cos(th)) / k,
                      6: th}}
    return {
        "Eeff": Eeff, "kappa": k, "theta": k * L,
        "tip": tip, "tol": tol, "dofs": list(dofs),
        "disp": disp,
        "end_moment": M,   # BeamEnd3D i 端 Mz 的符号（与 q[5]=−Mz 约定相反）
    }


def parse_probe(txt: str) -> dict:
    """解析 curvature_cr_probe 输出；只做读表，不重算力学。"""
    out: dict = {"disp": {}, "beam": {}, "converged": False}
    section = ""
    for line in txt.splitlines():
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            section = s
            continue
        if s.startswith("CONVERGED="):
            out["converged"] = s.split()[0].split("=")[1] == "1"
            continue
        if section == "[U]":
            parts = s.split()
            if len(parts) == 3:
                out["disp"].setdefault(int(parts[0]), {})[int(parts[1])] = float(parts[2])
        elif section == "[BEAM]":
            parts = s.split()
            if len(parts) == 8:
                out["beam"][(int(parts[0]), int(parts[1]))] = [float(x) for x in parts[2:]]
    return out


def run_probe(bin_dir: Path, dat: Path, out: Path) -> subprocess.CompletedProcess:
    return subprocess.run([str(bin_dir / "curvature_cr_probe.exe"), str(dat), str(out)],
                          capture_output=True, text=True, encoding="utf-8", errors="replace")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--cases", required=True)
    ap.add_argument("--reference", required=True)
    args = ap.parse_args()
    bin_dir, cases, ref = (Path(args.bin), Path(args.cases), Path(args.reference))
    ref.mkdir(parents=True, exist_ok=True)

    doc = {"generator": "curvature_cr_3d/build_reference.py",
           "formula": "κ=κ0+M/(E/(1+χφ)/Iz); θ=κL; x=sinθ/κ; y=(1−cosθ)/κ",
           "oracle": {}, "frozen_sha256": {}}
    for stem in NORMAL:
        exp = expected(stem)
        with tempfile.TemporaryDirectory() as td:
            out = Path(td) / f"{stem}.txt"
            cp = run_probe(bin_dir, cases / f"{stem}.dat", out)
            if cp.returncode != 0:
                raise SystemExit(f"{stem} 探针失败: {cp.stderr.strip()}")
            got = parse_probe(out.read_text(encoding="utf-8"))
            if not got["converged"]:
                raise SystemExit(f"{stem} 未收敛")
            tip = exp["tip"]
            for dof in exp["dofs"]:
                want = exp["disp"][tip][dof]
                got_v = got["disp"].get(tip, {}).get(dof, 0.0)
                rtol = 1e-9 if dof == 6 else exp["tol"]
                if not math.isclose(got_v, want, rel_tol=rtol, abs_tol=1e-8):
                    raise SystemExit(f"{stem} DOF{dof}: oracle={want} got={got_v}")
            mz = got["beam"].get((1, 1), [0]*6)[5]
            if not math.isclose(mz, exp["end_moment"], rel_tol=1e-6, abs_tol=1e-6):
                raise SystemExit(f"{stem} i端 Mz: oracle={exp['end_moment']} got={mz}")
            frozen = ref / f"{stem}.txt"
            frozen.write_bytes(out.read_bytes())
        doc["oracle"][stem] = exp
        doc["frozen_sha256"][f"{stem}.txt"] = sha256(frozen)
    (ref / "curvature_cr_3d.json").write_text(
        json.dumps(doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"冻结 {len(NORMAL)} 个共转曲率算例 -> {ref}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
