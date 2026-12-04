#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Kernel-level validation of 3D temperature loads (*TEMPERATURE / *ELEMENT_TEMPERATURE).

Every anchor is an independent Euler-Bernoulli closed form:
  * free uniform  : u_x = alpha*dT*L,  N = 0
  * fixed uniform : N = -E*A*alpha*dT
  * grad  free    : theta_y = alpha*dT/h*L,  w_z = -alpha*dT/(2h)*L^2
  * grad  fixed   : My = -E*Iy*alpha*dT/h
  * element UNIFORM == global *TEMPERATURE (same anchor)
  * zero pollution : no temperature block => all zero

Console output is pure ASCII on purpose (CTest log / PowerShell / redirect).
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

E, A, IY, IZ, J, G = 2e11, 0.01, 1e-4, 1e-4, 2e-4, 7.7e10
H, AL, DT, L = 1.0, 1.2e-5, 20.0, 10.0
MSYS_BIN = r"C:\msys64\mingw64\bin"

HEAD = """# 3D temperature kernel check: {name}
*NODE
1 0.0 0.0 0.0
2 5.0 0.0 0.0
3 10.0 0.0 0.0
*ET
1 BEAM
*MP
1 E={E}
*R
1 A={A} IY={IY} IZ={IZ} J={J} G={G} ALPHA={AL} H={H}
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
{bc}
{blocks}
*END
"""
BC_FREE = "1 1-6 0.0"
BC_FIXED = "1 1-6 0.0\n3 1-6 0.0"


def dat(name, bc, blocks):
    return HEAD.format(name=name, E=E, A=A, IY=IY, IZ=IZ, J=J, G=G,
                       AL=AL, H=H, bc=bc, blocks=blocks)


CASES = [
    {"name": "free_uniform", "dat": dat("free_uniform", BC_FREE,
        "*TEMPERATURE\n20\n"),
     "anchor": {"UX_3": AL * DT * L, "N_1": 0.0}},
    {"name": "fixed_uniform", "dat": dat("fixed_uniform", BC_FIXED,
        "*TEMPERATURE\n20\n"),
     "anchor": {"UX_3": 0.0, "N_1": -E * A * AL * DT}},
    {"name": "free_gradient", "dat": dat("free_gradient", BC_FREE,
        "*ELEMENT_TEMPERATURE\n1-2 GRADIENT 20\n"),
     "anchor": {"ROTY_3": AL * DT / H * L, "UZ_3": -AL * DT / (2 * H) * L * L,
                "My_1": 0.0}},
    {"name": "fixed_gradient", "dat": dat("fixed_gradient", BC_FIXED,
        "*ELEMENT_TEMPERATURE\n1-2 GRADIENT 20\n"),
     "anchor": {"ROTY_3": 0.0, "My_1": -E * IY * AL * DT / H}},
    {"name": "element_uniform", "dat": dat("element_uniform", BC_FREE,
        "*ELEMENT_TEMPERATURE\n1-2 UNIFORM 20\n"),
     "anchor": {"UX_3": AL * DT * L, "N_1": 0.0}},
    {"name": "zero_pollution", "dat": dat("zero_pollution", BC_FREE, ""),
     "anchor": {"UX_3": 0.0, "UZ_3": 0.0, "N_1": 0.0, "My_1": 0.0}},
]


def parse_report(text):
    disp, force = {}, {}
    section = 0
    for ln in text.splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        if "节点位移" in s or "节点 位移" in s:
            section = 1
            continue
        if "单元内力" in s or "单元 内力" in s:
            section = 2
            continue
        t = s.split()
        if section == 1 and len(t) >= 7:
            try:
                disp[int(t[0])] = [float(x) for x in t[1:7]]
            except ValueError:
                pass
        elif section == 2 and len(t) >= 2:
            kv = {}
            for tok in t[2:]:
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    try:
                        kv[k] = float(v)
                    except ValueError:
                        pass
            try:
                force[int(t[0])] = kv
            except ValueError:
                pass
    return disp, force


def scalars(disp, force):
    d3 = disp.get(3, [0.0] * 6)
    f1 = force.get(1, {})
    return {
        "UX_3": d3[0] if len(d3) > 0 else 0.0,
        "UZ_3": d3[2] if len(d3) > 2 else 0.0,
        "ROTY_3": d3[4] if len(d3) > 4 else 0.0,
        "N_1": f1.get("N", 0.0),
        "My_1": f1.get("My", 0.0),
    }


def read_fem(exe, dat_text, work, stem):
    p = work / (stem + ".dat")
    p.write_text(dat_text, encoding="utf-8")
    env = os.environ.copy()
    env["PATH"] = MSYS_BIN + os.pathsep + env.get("PATH", "")
    r = subprocess.run([str(exe), p.name], cwd=str(work), env=env,
                       capture_output=True, text=True, encoding="utf-8",
                       errors="replace", timeout=120)
    if r.returncode != 0:
        raise RuntimeError("solver rc=%d stderr=%s" % (r.returncode, r.stderr[-300:]))
    rp = work / (stem + ".report.txt")
    if not rp.exists():
        raise RuntimeError("no report.txt produced")
    return parse_report(rp.read_text(encoding="utf-8", errors="replace"))


def close(a, b):
    return abs(a - b) <= 1e-6 * max(1.0, abs(b))


def evaluate(case, disp, force):
    got = scalars(disp, force)
    rows = []
    for k, exp in case["anchor"].items():
        rows.append((k, got[k], exp, close(got[k], exp)))
    return rows


def negative_cases(exe, work):
    """Invalid inputs must be rejected explicitly, not silently zeroed."""
    rows = []
    bad = {
        "bad_kind": dat("bad_kind", BC_FREE, "*ELEMENT_TEMPERATURE\n1-2 WARP 20\n"),
        "grad_no_h": dat("grad_no_h", BC_FREE, "*ELEMENT_TEMPERATURE\n1-2 GRADIENT 20\n")
                     .replace(" ALPHA=1.2e-05 H=1", " ALPHA=1.2e-05"),
    }
    for name, text in bad.items():
        p = work / (name + ".dat")
        p.write_text(text, encoding="utf-8")
        env = os.environ.copy()
        env["PATH"] = MSYS_BIN + os.pathsep + env.get("PATH", "")
        r = subprocess.run([str(exe), p.name], cwd=str(work), env=env,
                           capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=120)
        rejected = r.returncode != 0 or (r.stderr and "错误" in r.stderr)
        rows.append((name + "_rejected", 1 if rejected else 0, 1, rejected))
    return rows


def report_block(name, rows, tally):
    ok = all(r[3] for r in rows)
    tally[0 if ok else 1] += 1
    for k, got, exp, passed in rows:
        tag = "PASS" if passed else "FAIL"
        print("  [%s] %-26s %-14s got=%.6g exp=%.6g" % (tag, name, k, got, exp))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True,
                    help="directory containing example_3d_report.exe")
    a = ap.parse_args()
    exe = Path(a.bin) / "example_3d_report.exe"
    if not exe.exists():
        print("[FAIL] solver not found: %s" % exe)
        return 1
    print("== 3D temperature kernel validation ==")
    print("solver: %s" % exe)
    tally = [0, 0]
    with tempfile.TemporaryDirectory(prefix="fem3d_temp_") as td:
        work = Path(td)
        for case in CASES:
            try:
                disp, force = read_fem(exe, case["dat"], work, case["name"])
                rows = evaluate(case, disp, force)
            except Exception as exc:                       # noqa: BLE001
                print("[FAIL] %-24s exception: %s" % (case["name"], exc))
                tally[1] += 1
                continue
            report_block(case["name"], rows, tally)
        try:
            report_block("negative", negative_cases(exe, work), tally)
        except Exception as exc:                            # noqa: BLE001
            print("[FAIL] negative exception: %s" % exc)
            tally[1] += 1
    print("Result: %d/%d passed" % (tally[0], tally[0] + tally[1]))
    return 0 if tally[1] == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
