#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 46 项：B1-B 内核级协作体系成桥态目标力自洽找形（COOP_FIND opt-in）。

离线 benchmark（不跑 ANSYS）：
* 冻结 coop_find.dat 重跑 cable_solver.exe → coop_ok=1、16 轮写回；
* 成桥索力与冻结 reference（Python 3B CB3D28 归档）逐值一致 rtol<1e-8；
* 源码契约：COOP_FIND 默认关、只在 SYSTEM=COOP 生效；
* 默认零污染：同案例去掉 COOP_FIND 行的输出 coop_ok=0（旧口径不变）。

用法: compare_combo_find_3d.py --bin <build> --cases <...> --reference <...>
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def read(p: Path) -> str:
    return p.read_text(encoding="utf-8", errors="replace")


def cable_tensions(txt: str) -> dict[int, float]:
    out: dict[int, float] = {}
    if "[CABLE]" not in txt:
        return out
    sec = txt.split("[CABLE]")[1].split("[")[0]
    for line in sec.splitlines():
        q = line.split()
        if len(q) >= 3 and q[0].strip().isdigit():
            out[int(q[0])] = float(q[2])
    return out


def section_kv(txt: str, section: str) -> dict[str, str]:
    if section not in txt:
        return {}
    sec = txt.split(section)[1].split("[")[0]
    out: dict[str, str] = {}
    for tok in sec.split():
        if "=" in tok:
            k, _, v = tok.partition("=")
            out[k] = v
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--cases", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--source", default=str(Path(__file__).resolve().parents[3] / "apps" / "cable_solver.cpp"))
    args = ap.parse_args()
    binp = Path(args.bin)
    exe = binp / "cable_solver.exe"
    src = read(Path(args.source))
    data = read(Path(args.cases) / "coop_find.dat")
    ref = cable_tensions(read(Path(args.reference) / "coop_find_cable.txt"))
    failed = 0
    total = 0

    def ck(label: str, ok: bool, detail: str = "") -> None:
        nonlocal failed, total
        total += 1
        if not ok:
            failed += 1
        print("  {:<6s} {}{}".format("PASS" if ok else "FAIL", label,
                                    "  " + detail if detail else ""))

    print("=" * 88)
    print("第 46 项 B1-B 内核级协作体系成桥态目标力自洽找形（opt-in）")
    print("=" * 88)

    ck("COOP_FIND 默认关", "bool coopFind = false" in src)
    ck("COOP_FIND 解析存在", 'key == "COOP_FIND"' in src)
    ck("仅协作体系启用", "cfg.cooperative && cfg.coopFind" in src)
    ck("写回只针对非悬索斜拉索", "suspElems.count(cfg.cables[k].elem)) continue" in src)

    with tempfile.TemporaryDirectory(prefix="coopfind_ctest_") as td:
        work = Path(td)
        # 1) opt-in 生效
        (work / "on.dat").write_text(data, encoding="utf-8")
        p = subprocess.run([str(exe), "on.dat"], cwd=str(work),
                           capture_output=True, text=True, encoding="utf-8",
                           errors="replace", timeout=600)
        ck("opt-in 内核 exit=0", p.returncode == 0, "exit={}".format(p.returncode))
        txt = read(work / "on_cable.txt")
        coop = section_kv(txt, "[COOPERATIVE]")
        ck("coop_ok=1", coop.get("coop_ok") == "1", str(coop.get("coop_ok")))
        ck("16 轮写回", coop.get("coop_find_cycles") == "16",
           str(coop.get("coop_find_cycles")))
        worst = 0.0
        got = cable_tensions(txt)
        common = sorted(set(got) & set(ref))
        for e in common:
            worst = max(worst, abs(got[e] - ref[e]) / max(1.0, abs(ref[e])))
        ck("与 reference 逐值一致", bool(common) and worst < 1e-8,
           "n={} worst={:.3e}".format(len(common), worst))

        # 2) 默认零污染：去掉开关后仍 coop_ok=0（旧口径）
        (work / "off.dat").write_text(
            data.replace("COOP_FIND=1\n", "").replace("COOP_FIND_MAX=16\n", ""),
            encoding="utf-8")
        p2 = subprocess.run([str(exe), "off.dat"], cwd=str(work),
                            capture_output=True, text=True, encoding="utf-8",
                            errors="replace", timeout=600)
        ck("默认路径 exit=0", p2.returncode == 0)
        coop2 = section_kv(read(work / "off_cable.txt"), "[COOPERATIVE]")
        ck("默认 coop_ok=0（零污染）", coop2.get("coop_ok") == "0",
           str(coop2.get("coop_ok")))
        ck("默认无 coop_find_cycles 行", "coop_find_cycles" not in coop2)

    print("-" * 88)
    print("  汇总: {}/{} 通过 ({})".format(
        total - failed, total, "PASS" if failed == 0 else "FAIL"))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
