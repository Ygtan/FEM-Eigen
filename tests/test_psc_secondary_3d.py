"""B-6 内核主线 CTest：*STAGE SECONDARY=1 主/次弯矩分离（JTG 3362 §6.1.6）。

锚点（解析 / 真内核双保险）：
- 静定悬臂 + 偏心直线束 Pe=900000 N, e=-0.4 m：M1 = −Pe·e = 360000 N·m，
  Mr = M1，M_p2 = M_r − M_1 ≈ 0。
- 两跨连续梁（中支座竖向约束）：中支座 E1/j 处 Mr ≈ -102857.142857，
  M1 = 360000，M_p2 ≈ -462857.142857（真次弯矩，非零）。
- 默认无 SECONDARY=1：输出无该段，逐位零污染。
- C ABI v1.1 与 exe 的 secondary 段逐字节一致。
"""

from __future__ import annotations

import argparse
import ctypes
import os
import subprocess
import sys
from pathlib import Path

SECTION = "stage prestress secondary"
HEAD = """# psc_secondary_probe
*NODE
1 0 0 0
3 8 0 0
*FILL 1 3
*ET
1 BEAM
*MP
1 E=2.06e+11
*R
1 A=0.18 IY=0.4 IZ=0.6 J=0.3 G=7.9e+10
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
1 1-6
"""
BOUNDS_2SPAN = "2 3\n3 3\n"


def dat(secondary: bool, continuous: bool) -> str:
    s = HEAD + (BOUNDS_2SPAN if continuous else "") + "*STAGE\n1 ACTIVE=1,2 "
    if secondary:
        s += "SECONDARY=1 "
    return s + "PRESTRESS=1-2:900000:-0.4\n*END\n"


def section_lines(text: str) -> list[str]:
    lines, active = [], False
    for line in text.splitlines():
        if line.strip() == SECTION:
            active = True
            lines.append(line)
            continue
        if active:
            if line.startswith("STAGE") and " Mp2=" in line:
                lines.append(line)
            else:
                break
    return lines


def parse_rows(lines: list[str]) -> dict[tuple[int, str], dict[str, float]]:
    out: dict[tuple[int, str], dict[str, float]] = {}
    for line in lines:
        if not line.startswith("STAGE"):
            continue
        head, _, rest = line.partition(" P=")
        elem_end = head.split(" E", 1)[1]
        eid, end = int(elem_end.split()[0]), elem_end.split()[1]
        vals = {}
        for tok in rest.split():
            k, sep, v = tok.partition("=")
            if sep and k in ("Np", "Mr", "M1", "Mp2"):
                vals[k] = float(v)
            elif sep and k == "PS":
                ps = {}
                for item in v.split(";"):
                    inner = item.split(":", 1)[-1]
                    for kv in inner.split(","):
                        kk, ss, vv = kv.partition("=")
                        if ss and kk in ("Pe", "e", "M1"):
                            ps[kk] = float(vv)
                vals["ps"] = ps
        out[(eid, end)] = vals
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    args = ap.parse_args()
    bindir = Path(args.bin)
    exe = bindir / "example_3d_grillage.exe"
    if not exe.is_file():
        exe = bindir / "example_3d_grillage"
    fails: list[str] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" | {detail}" if detail else ""))
        if not ok:
            fails.append(name)

    def run_exe(name: str, content: str) -> tuple[Path, str]:
        datp = bindir / name
        datp.write_text(content, encoding="utf-8")
        stem = datp.with_suffix("")
        r = subprocess.run([str(exe), str(datp)], capture_output=True, text=True,
                           timeout=120)
        if r.returncode != 0:
            raise RuntimeError(f"{exe.name} failed: {r.stderr.strip()}")
        return stem.with_name(stem.name + "_summary.txt"), datp

    canti_sum, _ = run_exe("psc_secondary_canti.dat", dat(True, False))
    canti_rows = parse_rows(section_lines(canti_sum.read_text(encoding="utf-8")))
    check("静定悬臂 4 个梁端 M_p2≈0 且 M1=360000",
          len(canti_rows) == 4
          and all(abs(v["Mp2"]) < 1e-3 and abs(v["M1"] - 360000.0) < 1e-3
                  and abs(v["Mr"] - 360000.0) < 1e-3
                  and abs(v["ps"]["Pe"] * v["ps"]["e"] + 360000.0) < 1e-3
                  for v in canti_rows.values()))

    span_sum, span_dat = run_exe("psc_secondary_2span.dat", dat(True, True))
    span_rows = parse_rows(section_lines(span_sum.read_text(encoding="utf-8")))
    mid = span_rows.get((1, "j"), {})
    check("两跨连续梁中支座 M_p2=-462857.142857 且 M_r=-102857.142857",
          abs(mid.get("Mp2", 0.0) + 462857.142857) < 1e-3
          and abs(mid.get("Mr", 0.0) + 102857.142857) < 1e-3
          and abs(mid.get("M1", 0.0) - 360000.0) < 1e-3
          and abs(mid.get("Mp2", 0.0) - (mid.get("Mr", 0.0) - mid.get("M1", 0.0))) < 1e-3)
    check("仅预应力工况真跑：连续梁 Mr ≠ 静定梁 Mr",
          abs(span_rows[(1, "i")]["Mr"] - canti_rows[(1, "i")]["Mr"]) > 1e3)

    def_sum, _ = run_exe("psc_secondary_default.dat", dat(False, True))
    check("默认无 SECONDARY=1 时零污染", SECTION not in def_sum.read_text(encoding="utf-8"))

    candidates = [bindir / "fem_eigen_c.dll", bindir / "libfem_eigen_c.so",
                  bindir / "libfem_eigen_c.dylib"]
    dll = next((p for p in candidates if p.is_file()), None)
    if dll is None:
        print("  [SKIP] 未找到 fem_eigen_c 共享库，跳过 C ABI 逐字节对拍")
    else:
        lib = ctypes.CDLL(str(dll))
        lib.fem_eigen_c_solve_3d.argtypes = [ctypes.c_char_p, ctypes.c_char_p,
                                             ctypes.POINTER(ctypes.c_char_p)]
        lib.fem_eigen_c_solve_3d.restype = ctypes.c_int
        lib.fem_eigen_c_free_string.argtypes = [ctypes.c_char_p]
        lib.fem_eigen_c_free_string.restype = None
        c_sum = bindir / "psc_secondary_cabi_summary.txt"
        diag = ctypes.c_char_p()
        rc = lib.fem_eigen_c_solve_3d(str(span_dat).encode(), str(c_sum).encode(),
                                      ctypes.byref(diag))
        if diag.value:
            lib.fem_eigen_c_free_string(diag)
        check("C ABI v1.1 求解成功", rc == 0)
        sec_exe = section_lines(span_sum.read_text(encoding="utf-8"))
        sec_cabi = section_lines(c_sum.read_text(encoding="utf-8"))
        check("C ABI 与 exe 的 secondary 段逐字节一致",
              bool(sec_exe) and sec_exe == sec_cabi, f"{len(sec_exe)} 行")

    print(f"\nB-6 SECONDARY=1 CTest: {len(fails)} 失败")
    return 1 if fails else 0


if __name__ == "__main__":
    raise SystemExit(main())
