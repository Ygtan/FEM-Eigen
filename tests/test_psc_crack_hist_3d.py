#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""B-6e 内核主线 CTest：*STAGE CRACKHIST=1 累计裂缝历史（受拉开裂不可逆）。

独立锚点（纯输出对比，不重算力学）：
- run A：两阶段 BOND=1（无 CRACKHIST）——阶段 2 行无 RHOHIST 列；
- run B：仅阶段 2 追加 CRACKHIST=1——除该关键字外与 A 逐字节相同；
- run B 阶段 2 行 RHOHIST >= RHOCR（消费累计包络），且
  RHOHIST == max(阶段 1 收敛 ρ, 阶段 2 即时 ρ)（包络在阶段收敛后更新）；
- run B 阶段 2 ETA <= run A 阶段 2 ETA（包络 ρ 更大 → s 更大 → η 不升）；
- run A/B 阶段 1 行逐字节相同（首阶段无历史消费、无 CRACKHIST 列）；
- 负向：CRACKHIST=1 无 BOND=1 拒绝、CRACKHIST=2 拒绝、首阶段 CRACKHIST=1 拒绝。
"""

from __future__ import annotations

import argparse
import subprocess
import tempfile
from pathlib import Path

E = 3.0e10
A = 0.18
IY = 0.004
IZ = 0.6
G = 1.25e10
FT = 2.0e6
L = 4.0
AP = 0.002
EP = 1.95e11
ECC = -0.4
P0 = 900000.0
PLOAD = 20000.0
LB = 2.0
S0 = 0.0005
SU = 0.004

HEAD = f"""# psc_crack_hist_probe
*NODE
1 0 0 0
3 {L} 0 0
*FILL 1 3
*ET
1 BEAM
*MP
1 E={E}
*R
1 A={A} IY={IY} IZ={IZ} J=0.3 G={G} MATKIND=CONCRETE MATFT={FT}
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
1 1-6
"""
BOND_KW = f"BOND=1 BONDL={LB} BONDS0={S0} BONDSU={SU}"
PS_KW = f"PRESTRESS=1-2:P={P0}:E={ECC}:AP={AP}:EP={EP}"

PASS: list[str] = []
FAIL: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> bool:
    (PASS if ok else FAIL).append(name)
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    return ok


def dat(stage2_kw: str) -> str:
    """阶段 1 张拉+BOND；阶段 2 COUPLE+BOND(+CRACKHIST) + 外载。"""
    return (HEAD
            + f"*STAGE\n1 ACTIVE=1,2 COUPLE=1 {BOND_KW} {PS_KW}\n"
            + f"2 COUPLE=1 {BOND_KW} {stage2_kw}\n"
            + f"*STAGE_LOAD\n2 NODE=3 DOF=3 VALUE=-{PLOAD}\n"
            + "*END\n")


def parse_bond(text: str) -> dict[tuple[int, int], dict[str, float]]:
    """stage bond slip 行 → {(stage, elem): {k: v}}（无该键的行如实缺失）。"""
    out: dict[tuple[int, int], dict[str, float]] = {}
    active = False
    for line in text.splitlines():
        s = line.strip()
        if s == "stage bond slip":
            active = True
            continue
        if active:
            if s.startswith("STAGE") and " E" in s:
                toks = s.split()
                st = int(toks[0].replace("STAGE", ""))
                eid = int(toks[1].replace("E", ""))
                kv: dict[str, float] = {}
                for tok in toks[2:]:
                    k, sep, v = tok.partition("=")
                    if sep:
                        try:
                            kv[k] = float(v)
                        except ValueError:
                            pass
                out[(st, eid)] = kv
            elif s.startswith("[") or (s and "=" in s and not s.startswith("STAGE")):
                break
    return out


def run_case(exe: Path, work: Path, tag: str, text: str) -> str:
    d = work / tag
    d.mkdir(parents=True)
    (d / "m.dat").write_text(text, encoding="utf-8", newline="\n")
    r = subprocess.run([str(exe), "m.dat"], cwd=d, capture_output=True, text=True)
    if r.returncode != 0:
        raise AssertionError(f"{tag} 求解失败 rc={r.returncode}: {r.stderr[-300:]}")
    for cand in (d / "m_summary.txt", d / "m_cable.txt", d / "m.txt"):
        if cand.is_file():
            return cand.read_text(encoding="utf-8", errors="replace")
    raise AssertionError(f"{tag} 无输出文件")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    args = ap.parse_args()
    exe = Path(args.bin) / "example_3d_grillage.exe"
    ok = True
    print("== B-6e cumulative crack history ==")

    with tempfile.TemporaryDirectory(prefix="b6e_") as td:
        work = Path(td)
        if not exe.is_file():
            print("SKIP example_3d_grillage.exe missing")
            return 0
        txt_a = run_case(exe, work, "a", dat(""))
        txt_b = run_case(exe, work, "b", dat("CRACKHIST=1"))
        rows_a = parse_bond(txt_a)
        rows_b = parse_bond(txt_b)

        ok &= check("两 run 均产出 stage bond slip 且覆盖 2 阶段",
                    (1, 1) in rows_a and (2, 1) in rows_a
                    and (1, 1) in rows_b and (2, 1) in rows_b)
        # 阶段 1 行逐字节相同（首阶段无历史消费、无 CRACKHIST 列）
        a1 = next(ln for ln in txt_a.splitlines()
                  if ln.strip().startswith("STAGE1 E1 RHOCR"))
        b1 = next(ln for ln in txt_b.splitlines()
                  if ln.strip().startswith("STAGE1 E1 RHOCR"))
        ok &= check("阶段 1 行逐字节相同（无历史消费）", a1 == b1)
        # run A 阶段 2 无 RHOHIST 列（零污染）
        a2_line = next(ln for ln in txt_a.splitlines()
                       if ln.strip().startswith("STAGE2 E1 RHOCR"))
        ok &= check("run A（默认）阶段 2 行无 RHOHIST 列",
                    "RHOHIST" not in a2_line)
        # run B 阶段 2 行有 RHOHIST 且 >= RHOCR
        b2 = rows_b[(2, 1)]
        ok &= check("run B 阶段 2 行含 RHOHIST 且严格大于 RHOCR（包络真实生效）",
                    "RHOHIST" in b2 and b2["RHOHIST"] > b2["RHOCR"] + 1e-12,
                    f"RHOHIST={b2.get('RHOHIST')} RHOCR={b2['RHOCR']}")
        rho1 = rows_b[(1, 1)]["RHOCR"]
        ok &= check("RHOHIST == max(阶段 1 收敛 ρ, 阶段 2 即时 ρ)",
                    abs(b2["RHOHIST"] - max(rho1, b2["RHOCR"])) < 1e-12,
                    f"rho1={rho1} now={b2['RHOCR']} hist={b2['RHOHIST']}")
        # 包络生效方向性：B 的 η 不高于 A
        ok &= check("run B 阶段 2 ETA < run A 阶段 2 ETA（历史包络压低传递效率）",
                    b2["ETA"] < rows_a[(2, 1)]["ETA"] - 1e-12,
                    f"etaA={rows_a[(2, 1)]['ETA']} etaB={b2['ETA']}")
        ok &= check("run B 阶段 2 SLIP > run A 阶段 2 SLIP",
                    b2["SLIP"] > rows_a[(2, 1)]["SLIP"] + 1e-15,
                    f"sA={rows_a[(2, 1)]['SLIP']} sB={b2['SLIP']}")

        # 负向：CRACKHIST=1 无 BOND=1
        bad1 = HEAD + f"*STAGE\n1 ACTIVE=1,2 COUPLE=1 {PS_KW}\n" \
            + "2 COUPLE=1 CRACKHIST=1\n*STAGE_LOAD\n2 NODE=3 DOF=3 " \
            + f"VALUE=-{PLOAD}\n*END\n"
        d = work / "neg1"
        d.mkdir()
        (d / "m.dat").write_text(bad1, encoding="utf-8", newline="\n")
        r = subprocess.run([str(exe), "m.dat"], cwd=d, capture_output=True, text=True)
        ok &= check("CRACKHIST=1 无 BOND=1 显式拒绝", r.returncode != 0,
                    f"rc={r.returncode}")
        # 负向：CRACKHIST=2
        bad2 = dat("CRACKHIST=2")
        d = work / "neg2"
        d.mkdir()
        (d / "m.dat").write_text(bad2, encoding="utf-8", newline="\n")
        r = subprocess.run([str(exe), "m.dat"], cwd=d, capture_output=True, text=True)
        ok &= check("CRACKHIST=2 显式拒绝", r.returncode != 0, f"rc={r.returncode}")
        # 负向：首阶段 CRACKHIST=1（无历史可累计）
        bad3 = (HEAD + f"*STAGE\n1 ACTIVE=1,2 COUPLE=1 {BOND_KW} CRACKHIST=1 {PS_KW}\n"
                + f"2 COUPLE=1 {BOND_KW}\n"
                + f"*STAGE_LOAD\n2 NODE=3 DOF=3 VALUE=-{PLOAD}\n*END\n")
        d = work / "neg3"
        d.mkdir()
        (d / "m.dat").write_text(bad3, encoding="utf-8", newline="\n")
        r = subprocess.run([str(exe), "m.dat"], cwd=d, capture_output=True, text=True)
        ok &= check("首阶段 CRACKHIST=1 显式拒绝", r.returncode != 0,
                    f"rc={r.returncode}")

    print("结果：" + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
