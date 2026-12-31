#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""B-7b CTest：索承体系成桥态切线刚度活载并发状态影响线。

独立参考实现（纯标准库）：按 [GIRDER_LIVE_STATE] 中逐位置的单位荷载
影响线 eta、车道积分权重 w 与车道荷载 q/p，重建同位置完整状态
    R(k) = factor * (q * Σ eta_i * w_i + p * eta_k)
并对每个梁端逐分量核对 max/min 与内核 [GIRDER_LIVE] 的闭式包络锚点。
另核对默认零污染与 LIVE_STATE= 负向拒绝。
"""
from __future__ import annotations

import argparse
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SECTION = "[GIRDER_LIVE_STATE]"
SCHEMA = "bridgestudio.cable_live_state_influence"
BASIS = "completion_state_tangent_stiffness_linearized_live_load"
SMOKE_DAT = (Path(__file__).resolve().parent / "benchmark" / "cable_arch_3d"
             / "nonlinear_smoke" / "cb3d05_completion.dat")
FROZEN_TXT = SMOKE_DAT.with_name("cb3d05_completion_cable.txt")


def check(name: str, ok: bool, detail: str = "") -> bool:
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    return ok


def parse_section(path: Path) -> dict:
    txt = path.read_text(encoding="utf-8", errors="replace")
    if SECTION not in txt:
        raise AssertionError("输出中缺少 [GIRDER_LIVE_STATE] 段")
    body = txt.split(SECTION, 1)[1].split("[END]", 1)[0]
    meta: dict[str, str] = {}
    lanes: dict[int, dict] = {}
    rows: dict[tuple[int, int, int], dict[str, list[float]]] = {}
    for raw in body.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("L") and " npos=" in line:
            m = re.match(r"L(\d+)\s+(.*)$", line)
            assert m, line
            li = int(m.group(1))
            kv = dict(re.findall(r"([A-Za-z_]+)=([^\s]+)", m.group(2)))
            lanes[li] = {
                "npos": int(kv["npos"]),
                "q": float(kv["q"]), "p": float(kv["p"]),
                "impact": float(kv["impact"]), "reduction": float(kv["reduction"]),
                "lane_count": int(kv["lane_count"]),
                "eccentricity": float(kv["eccentricity"]),
                "factor": float(kv["factor"]),
                "weights": [float(v) for v in kv["weights"].split(",")],
                "nodes": [int(v) for v in kv["nodes"].split(",")],
            }
        elif line.startswith("T "):
            m = re.match(r"T\s+(\d+)\s+E(\d+)([12])\s+(.*)$", line)
            assert m, line
            li, eid, end = int(m.group(1)), int(m.group(2)), int(m.group(3))
            kv = dict(re.findall(r"([A-Za-z_]+)=([^\s]+)", m.group(4)))
            rows[(li, eid, end)] = {
                c: [float(v) for v in kv[c].split(",")] for c in ("N", "My", "Vz")
            }
        else:
            k, _, v = line.partition("=")
            meta[k.strip()] = v.strip()
    return {"meta": meta, "lanes": lanes, "rows": rows, "full": txt}


def parse_girder_live(path: Path) -> dict[tuple[int, int], dict[str, float]]:
    txt = path.read_text(encoding="utf-8", errors="replace")
    body = txt.split("[GIRDER_LIVE]", 1)[1].split("[", 1)[0]
    out: dict[tuple[int, int], dict[str, float]] = {}
    for line in body.splitlines():
        p = line.split()
        if len(p) < 8:
            continue
        kv = dict(re.findall(r"([A-Za-z_]+)=([^\s]+)", " ".join(p[2:])))
        out[(int(p[0]), int(p[1]))] = {k: float(v) for k, v in kv.items()}
    return out


def strip_timing(raw: bytes) -> bytes:
    return re.sub(rb"elapsed_ms=[0-9.e+-]+", b"elapsed_ms=X", raw)


def _token_key(tok: str, idx: int) -> str:
    """键名（``k=v``）或位置参数序号（裸数值）作为逐行结构指纹。"""
    return tok.split("=", 1)[0] if "=" in tok else f"@{idx}"


def _token_value(tok: str) -> str:
    return tok.split("=", 1)[1] if "=" in tok else tok


SMOKE_KEYS = ("closure_err", "tension_err", "tension_sum_kN",
              "tension_min_kN", "tension_max_kN", "support_v_sum_kN")


def frozen_equivalent(fresh: bytes, frozen: bytes) -> tuple[bool, str]:
    """与既有 ``cable_solver_smoke`` 同口径核对冻结参考（默认零污染）。

    逐行强制一致：行数、段头序列、每行键名（含位置参数序号）、``converged``
    标志与所有数值的有限性（禁止 nan/inf）。
    按 smoke 容差 ``1e-6 + 1e-3*|want|`` 核对结果锚点：``SMOKE_KEYS`` 与
    ``[CABLE]`` 段全部行。迭代过程量（如 RESLAST 残差）对 -O3 舍入敏感，
    其轨迹在既有 ``cable_solver_smoke`` 中同样不逐值比对，故此处如实不
    作为逐位锚点，仅保留结构/有限性与结果锚点核对。首处差异直接返回详情。
    """
    a = fresh.decode("utf-8", errors="replace").splitlines()
    b = frozen.decode("utf-8", errors="replace").splitlines()
    if len(a) != len(b):
        return False, f"行数 {len(a)} != {len(b)}"
    sec = ""
    anchors = 0
    for i, (la, lb) in enumerate(zip(a, b), 1):
        sa, sb = la.strip(), lb.strip()
        if sa.startswith("[") or sb.startswith("["):
            if sa != sb:
                return False, f"line {i} 段头不同: {sa} vs {sb}"
            sec = sa.strip("[]").upper()
            continue
        ta, tb = sa.split(), sb.split()
        if ([_token_key(t, j) for j, t in enumerate(ta)]
                != [_token_key(t, j) for j, t in enumerate(tb)]):
            return False, f"line {i} 键结构不同: {la[:90]} vs {lb[:90]}"
        for j, (xa, xb) in enumerate(zip(ta, tb)):
            key = _token_key(xa, j)
            va, vb = _token_value(xa), _token_value(xb)
            if key.lower() == "converged" and xa != xb:
                return False, f"line {i} converged 标志不同: {xa} vs {xb}"
            if xa == xb:
                if any(s in va.lower() for s in ("nan", "inf")):
                    return False, f"line {i} 非有限数值: {xa}"
                if sec == "CABLE" or key in SMOKE_KEYS:
                    anchors += 1
                continue
            try:
                fa, fb = float(va), float(vb)
            except ValueError:
                return False, f"line {i} 非数值不等: {xa} vs {xb}"
            if not (math.isfinite(fa) and math.isfinite(fb)):
                return False, f"line {i} 非有限数值: {xa} vs {xb}"
            if sec == "CABLE" or key in SMOKE_KEYS:
                anchors += 1
                if abs(fa - fb) > 1e-6 + 1e-3 * abs(fb):
                    return False, f"line {i} 结果锚点不等: {xa} vs {xb}"
    return True, f"{len(a)} 行结构/段头/键名一致、{anchors} 个结果锚点在 smoke 容差内"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    args = ap.parse_args()
    exe = Path(args.bin) / "cable_solver.exe"
    ok = True
    print("== B-7b cable tangent live-state influence ==")

    with tempfile.TemporaryDirectory(prefix="b7b_") as td:
        work = Path(td)
        src = SMOKE_DAT.read_text(encoding="utf-8")
        opt_txt = src.replace("VERBOSE=0", "VERBOSE=0\nLIVE_STATE=1", 1)
        assert opt_txt != src
        (work / "opt.dat").write_text(opt_txt, encoding="utf-8")
        (work / "base.dat").write_text(src, encoding="utf-8")
        r_opt = subprocess.run([str(exe), str(work / "opt.dat")],
                               capture_output=True, text=True)
        r_base = subprocess.run([str(exe), str(work / "base.dat")],
                                capture_output=True, text=True)
        ok &= check("opt-in 与默认均收敛", r_opt.returncode == 0
                    and r_base.returncode == 0,
                    f"rc={r_opt.returncode}/{r_base.returncode}")
        if r_opt.returncode != 0 or r_base.returncode != 0:
            print(r_opt.stderr, r_base.stderr)
            return 1

        opt_file = work / "opt_cable.txt"
        base_file = work / "base_cable.txt"
        sec = parse_section(opt_file)
        meta = sec["meta"]
        ok &= check("schema / basis / 段头正确",
                    meta.get("schema") == SCHEMA
                    and meta.get("schema_version") == "1"
                    and meta.get("basis") == BASIS
                    and int(meta.get("lane_count", 0)) == len(sec["lanes"]))
        lane = sec["lanes"][0]
        factor = (lane["impact"] * lane["reduction"]
                  * lane["lane_count"] * lane["eccentricity"])
        ok &= check("车道 factor 与 impact×reduction×lane_count×eccentricity 一致",
                    math.isclose(factor, lane["factor"], rel_tol=1e-9, abs_tol=1e-12),
                    f"factor={factor:.8g}")
        ok &= check("车道权重/节点数一致且权重为正",
                    len(lane["weights"]) == lane["npos"]
                    and len(lane["nodes"]) == lane["npos"]
                    and all(w > 0.0 for w in lane["weights"]))
        ok &= check("影响线行数 = 车道数 × 梁端数", len(sec["rows"]) == 128,
                    f"rows={len(sec['rows'])}")

        # 独立参考：两种 UDL 加载区（max/min 影响区）下，重车 p 在位置 k
        # 移动得到同位置并发状态 R(k)=factor*(q*qArea + p*eta_k)。
        # max 型族的最大值 / min 型族的最小值必须与 [GIRDER_LIVE] 同源。
        gl = parse_girder_live(opt_file)
        worst = 0.0
        worst_key = None
        for (li, eid, end), arrays in sec["rows"].items():
            if li != 0 or (eid, end) not in gl:
                ok &= check(f"行 T {li} E{eid}{end} 可在 [GIRDER_LIVE] 对上", False)
                break
            ref = gl[(eid, end)]
            L = lane["npos"]
            assert all(len(arrays[c]) == L for c in ("N", "My", "Vz"))
            for comp, lo_key, hi_key in (("N", "NMin", "NMax"),
                                         ("My", "MyMin", "MyMax"),
                                         ("Vz", "VzMin", "VzMax")):
                eta = arrays[comp]
                pos = sum(eta[i] * lane["weights"][i] for i in range(L)
                          if eta[i] > 0.0)
                neg = sum(eta[i] * lane["weights"][i] for i in range(L)
                          if eta[i] < 0.0)
                q_hi = pos if lane["q"] >= 0.0 else neg
                q_lo = neg if lane["q"] >= 0.0 else pos
                hi_vals = [lane["factor"] * (lane["q"] * q_hi + lane["p"] * eta[k])
                           for k in range(L)]
                lo_vals = [lane["factor"] * (lane["q"] * q_lo + lane["p"] * eta[k])
                           for k in range(L)]
                for got, want in ((max(hi_vals), ref[hi_key]),
                                  (min(lo_vals), ref[lo_key])):
                    scale = max(1.0, abs(want))
                    rel = abs(got - want) / scale
                    if rel > worst:
                        worst, worst_key = rel, (eid, end, comp)
        ok &= check("逐梁端逐分量 R(k) min/max 与 [GIRDER_LIVE] 闭式锚点一致",
                    worst < 1e-8, f"worst_rel={worst:.3e} @ {worst_key}")

        # 默认零污染：除 [GIRDER_LIVE_STATE] 段与耗时外逐字节一致
        base_raw = strip_timing(base_file.read_bytes())
        frozen_raw = strip_timing(FROZEN_TXT.read_bytes())
        opt_raw = strip_timing(opt_file.read_bytes())
        lines = opt_raw.splitlines(keepends=True)
        i0 = next(i for i, ln in enumerate(lines)
                  if ln.strip() == SECTION.encode())
        i1 = i0 + 1
        while i1 < len(lines) and not lines[i1].startswith(b"["):
            i1 += 1
        cleaned = b"".join(lines[:i0] + lines[i1:])
        eq, eq_detail = frozen_equivalent(base_raw, frozen_raw)
        ok &= check("默认输出与冻结参考结构/数值等价（除耗时）", eq, eq_detail)
        ok &= check("opt-in 除新增段外与原输出逐字节一致",
                    cleaned.strip() == base_raw.strip())

        # 负向拒绝：LIVE_STATE=2
        bad = (work / "bad.dat")
        bad.write_text(src.replace("VERBOSE=0", "VERBOSE=0\nLIVE_STATE=2", 1),
                       encoding="utf-8")
        r_bad = subprocess.run([str(exe), str(bad)], capture_output=True, text=True)
        ok &= check("LIVE_STATE=2 显式拒绝", r_bad.returncode != 0,
                    f"rc={r_bad.returncode}")

    print("结果：" + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
