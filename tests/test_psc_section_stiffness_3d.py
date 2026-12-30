"""B-6b 内核主线 CTest：*STAGE COUPLE=1 钢束—混凝土组合截面协同刚度演化。

闭式锚点（真内核）：
- 4 m 悬臂梁（2 单元），阶段 1 张拉偏心直线束 AP=0.002 m²、EP=1.95e11 Pa、
  e=-0.4 m；阶段 2 施加外载 P=10000 N，此时组合截面刚度
  EIy = E·Iy + Ep·Ap·e²，阶段 2 的竖向增量位移应为 −P·L³/(3·EIy)。
- 对照 COUPLE=0：Δu_comb/Δu_plain = E·Iy / (E·Iy + Ep·Ap·e²)。
- 生命周期：PRESTRESS_OFF 后 EAP/EIYP 归零，PRESTRESS_ON 后恢复。
- 默认无 COUPLE=1 时零污染；非法 AP/EP/COUPLE 显式拒绝；
  C ABI v1.1 与 exe 的 section stiffness 段逐字节一致。
"""

from __future__ import annotations

import argparse
import ctypes
import subprocess
from pathlib import Path

SECTION = "stage section stiffness"
E = 2.06e11
IY = 0.004
A = 0.18
L = 4.0
AP = 0.002
EP = 1.95e11
ECC = -0.4
P = 10000.0
EAC = E * A
EIYC = E * IY
EAP = EP * AP
EIYP = EAP * ECC * ECC

HEAD = f"""# psc_section_stiffness_probe
*NODE
1 0 0 0
3 {L} 0 0
*FILL 1 3
*ET
1 BEAM
*MP
1 E={E}
*R
1 A={A} IY={IY} IZ=0.6 J=0.3 G=7.9e+10
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
1 1-6
"""


def dat(couple: bool, with_apep: bool = True, extra_stages: str = "") -> str:
    ps = (f"PRESTRESS=1-2:P=900000:E={ECC}"
          + (f":AP={AP}:EP={EP}" if with_apep else ""))
    flag = "COUPLE=1 " if couple else ""
    s = HEAD + "*STAGE\n1 ACTIVE=1,2 " + flag + ps + "\n"
    s += "2 " + flag + "\n"
    if extra_stages:
        s += extra_stages
    s += "*STAGE_LOAD\n2 NODE=3 DOF=3 VALUE=-10000\n"
    return s + "*END\n"


def section_lines(text: str) -> list[str]:
    lines, active = [], False
    for line in text.splitlines():
        if line.strip() == SECTION:
            active = True
            lines.append(line)
            continue
        if active:
            if line.startswith("STAGE") and " EIY=" in line:
                lines.append(line)
            else:
                break
    return lines


def parse_rows(lines: list[str]) -> dict[tuple[int, int], dict[str, float | str]]:
    out: dict[tuple[int, int], dict[str, float | str]] = {}
    for line in lines:
        if not line.startswith("STAGE"):
            continue
        head, _, rest = line.partition(" Eeff=")
        st = int(head.split()[0][5:])
        eid = int(head.split()[1][1:])
        vals: dict[str, float | str] = {}
        for tok in ("Eeff=" + rest).split():
            k, sep, v = tok.partition("=")
            if not sep:
                continue
            if k == "T":
                vals[k] = v
            elif k in ("Eeff", "A", "IY", "EAC", "EIYC", "EAP", "EIYP", "EA", "EIY"):
                vals[k] = float(v)
        out[(st, eid)] = vals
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

    def run_exe(name: str, content: str, expect_ok: bool = True) -> tuple[Path, subprocess.CompletedProcess[str]]:
        datp = bindir / name
        datp.write_text(content, encoding="utf-8")
        r = subprocess.run([str(exe), str(datp)], capture_output=True, text=True,
                           timeout=120)
        if expect_ok and r.returncode != 0:
            raise RuntimeError(f"{exe.name} failed: {r.stderr.strip()}")
        return datp.with_name(datp.stem + "_summary.txt"), r

    # 阶段 1：张拉 + 组合截面；阶段 2：外载 + 组合截面
    c_sum, _ = run_exe("psc_section_couple.dat", dat(True))
    c_text = c_sum.read_text(encoding="utf-8")
    rows = parse_rows(section_lines(c_text))
    check("两阶段×两单元输出 4 行组合截面刚度",
          len(rows) == 4
          and all(abs(float(r["Eeff"]) - E) < 1e-3
                  and abs(float(r["EAC"]) - EAC) < 1e-1
                  and abs(float(r["EIYC"]) - EIYC) < 1e-1
                  and abs(float(r["EAP"]) - EAP) < 1e-1
                  and abs(float(r["EIYP"]) - EIYP) < 1e-1
                  and abs(float(r["EA"]) - (EAC + EAP)) < 1e-1
                  and abs(float(r["EIY"]) - (EIYC + EIYP)) < 1e-1
                  and r["T"] == "1:1"
                  for r in rows.values()))

    # summary 输出「stage displacement envelope」（各阶段增量位移的 min/max）
    # 与「final stage displacement」（累计）；阶段 1 预应力弯矩位移更负，
    # 故 N3 dof3 的 max 对应阶段 2 外载增量，且 final ≈ min + max。
    def stage2_disp(text: str) -> tuple[float, float, float]:
        lo = hi = fin = None
        for line in text.splitlines():
            if line.startswith("N3 dof3 min=") and lo is None:
                lo = float(line.split("min=")[1].split()[0])
                hi = float(line.split("max=")[1])
            elif line.startswith("N3 dof3 u="):
                fin = float(line.split("u=")[1])
        assert lo is not None and hi is not None and fin is not None
        return lo, hi, fin

    p_sum, _ = run_exe("psc_section_plain.dat", dat(False))
    p_text = p_sum.read_text(encoding="utf-8")
    lo_c, hi_c, fin_c = stage2_disp(c_text)
    lo_p, hi_p, fin_p = stage2_disp(p_text)
    delta_c = -P * L ** 3 / (3.0 * (EIYC + EIYP))
    delta_p = -P * L ** 3 / (3.0 * EIYC)
    check("组合截面阶段 2 增量位移命中闭式 −PL³/(3EIy_comb)",
          abs(hi_c - delta_c) < 1e-5 * abs(delta_c)
          and abs(fin_c - (lo_c + hi_c)) < 1e-7,
          f"got={hi_c:.9g} want={delta_c:.9g}")
    check("COUPLE=0 阶段 2 增量位移命中纯混凝土闭式",
          abs(hi_p - delta_p) < 1e-5 * abs(delta_p)
          and abs(fin_p - (lo_p + hi_p)) < 1e-7,
          f"got={hi_p:.9g} want={delta_p:.9g}")
    check("刚度比精确等于 EIyc/(EIyc+EIyp)",
          abs(hi_c / hi_p - EIYC / (EIYC + EIYP)) < 1e-5)
    check("COUPLE=0 时零污染（无 section stiffness 段）",
          SECTION not in p_text)

    # 生命周期：放张 → 组合刚度消失；重新激活 → 恢复
    life = ("2 COUPLE=1 PRESTRESS_OFF=1:1\n"
            "3 COUPLE=1 PRESTRESS_ON=1:1\n")
    life_dat = (HEAD + "*STAGE\n1 ACTIVE=1,2 COUPLE=1 "
                + f"PRESTRESS=1-2:P=900000:E={ECC}:AP={AP}:EP={EP}\n"
                + life + "*END\n")
    l_sum, _ = run_exe("psc_section_lifecycle.dat", life_dat)
    lrows = parse_rows(section_lines(l_sum.read_text(encoding="utf-8")))
    check("放张阶段 EAP=EIYP=0、重新激活恢复",
          abs(float(lrows[(2, 1)]["EAP"])) < 1e-6
          and abs(float(lrows[(2, 1)]["EIYP"])) < 1e-6
          and abs(float(lrows[(2, 1)]["EIY"]) - EIYC) < 1e-1
          and abs(float(lrows[(3, 1)]["EAP"]) - EAP) < 1e-1
          and abs(float(lrows[(3, 1)]["EIYP"]) - EIYP) < 1e-1)

    # 负向突变：非法输入显式拒绝
    bad = {
        "AP 无 EP": dat(True).replace(f":AP={AP}:EP={EP}", f":AP={AP}"),
        "EP 无 AP": dat(True).replace(f":AP={AP}:EP={EP}", f":EP={EP}"),
        "AP 非正": dat(True).replace(f":AP={AP}:EP={EP}", f":AP=-1:EP={EP}"),
        "COUPLE=2": dat(True).replace("COUPLE=1", "COUPLE=2"),
        "COUPLE=1 但无 AP/EP 束": dat(True, with_apep=False),
    }
    for name, content in bad.items():
        _, r = run_exe("psc_section_bad.dat", content, expect_ok=False)
        check(f"负向突变拒绝：{name}", r.returncode != 0,
              r.stderr.strip().splitlines()[-1][:110] if r.stderr.strip() else "")

    # C ABI v1.1 逐字节对拍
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
        c_abi_sum = bindir / "psc_section_cabi_summary.txt"
        diag = ctypes.c_char_p()
        rc = lib.fem_eigen_c_solve_3d(str(bindir / "psc_section_couple.dat").encode(),
                                      str(c_abi_sum).encode(), ctypes.byref(diag))
        if diag.value:
            lib.fem_eigen_c_free_string(diag)
        check("C ABI v1.1 求解成功", rc == 0)
        sec_exe = section_lines(c_text)
        sec_cabi = section_lines(c_abi_sum.read_text(encoding="utf-8"))
        check("C ABI 与 exe 的 section stiffness 段逐字节一致",
              bool(sec_exe) and sec_exe == sec_cabi, f"{len(sec_exe)} 行")

    print(f"\nB-6b COUPLE=1 CTest: {len(fails)} 失败")
    return 1 if fails else 0


if __name__ == "__main__":
    raise SystemExit(main())
