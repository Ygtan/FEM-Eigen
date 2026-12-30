"""B-6c 内核主线 CTest：*STAGE COUPLE=1 水平向偏心与扭转协同刚度。

闭式锚点（真内核）：
- 4 m 悬臂梁（2 单元），阶段 1 张拉偏心直线束 E=-0.4 m、EY=0.25 m、
  AP=0.002 m²、EP=1.95e11 Pa；混凝土 E=2.06e11、IZ=0.6、J=0.3、G=7.9e10：
    EIz = E·IZ + Ep·Ap·EY²
    GJ  = (Eeff/E)·G·J + Ep·Ap·(EY²+E²)
  阶段 2 端水平力 Fy=10000 N → uy = Fy·L³/(3·EIz)
  阶段 3 端扭矩 T=10000 N·m → θx = T·L/GJ
- EYPROFILE 分段线性积分均值：⟨ey²⟩=(y1²+y1·y2+y2²)/3，且 GJP=EIYP+EIZP。
- 放张阶段 EY 列消失（回退 B-6b 逐字节列序），重激活恢复。
- 显式拒绝无 COUPLE / 无 AP-EP / EY 与 EYPROFILE 并存 / 点数不符 / 非有限值。
- 默认 COUPLE=0 零污染；C ABI v1.1 与 exe 的 section stiffness 段逐字节一致。
"""

from __future__ import annotations

import argparse
import ctypes
import subprocess
from pathlib import Path

SECTION = "stage section stiffness"
E = 2.06e11
A = 0.18
IY = 0.004
IZ = 0.6
J = 0.3
G = 7.9e10
L = 4.0
AP = 0.002
EP = 1.95e11
EZ = -0.4
EY = 0.25
F = 10000.0
T = 10000.0
EAP = EP * AP
EIYP = EAP * EZ * EZ
EIZP = EAP * EY * EY
EIYC = E * IY
EIZC = E * IZ
GJC = G * J
GJP = EAP * (EY * EY + EZ * EZ)
EIY_COMB = EIYC + EIYP
EIZ_COMB = EIZC + EIZP
GJ_COMB = GJC + GJP

HEAD = f"""# psc_section_stiffness_lateral_probe
*NODE
1 0 0 0
3 {L} 0 0
*FILL 1 3
*ET
1 BEAM
*MP
1 E={E}
*R
1 A={A} IY={IY} IZ={IZ} J={J} G={G}
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
1 1-6
"""


def dat(couple: bool = True, extra_stages: str = "",
        ps_override: str | None = None) -> str:
    if ps_override is not None:
        ps = ps_override
    elif couple:
        ps = (f"PRESTRESS=1-2:P=900000:E={EZ}:EY={EY}"
              f":AP={AP}:EP={EP}")
    else:
        # COUPLE=0 对照：等价荷载位置模式，不写 B-6c 水平偏心字段
        ps = f"PRESTRESS=1-2:900000:{EZ}"
    flag = "COUPLE=1 " if couple else ""
    s = HEAD + "*STAGE\n1 ACTIVE=1,2 " + flag + ps + "\n"
    s += "2 " + flag + "\n3 " + flag + "\n"
    if extra_stages:
        s += extra_stages
    s += (f"*STAGE_LOAD\n2 NODE=3 DOF=2 VALUE={F}\n"
          f"3 NODE=3 DOF=4 VALUE={T}\n")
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
    keys = ("Eeff", "A", "IY", "EAC", "EIYC", "EAP", "EIYP", "EA", "EIY",
            "IZ", "G", "J", "EIZC", "EIZP", "EIZ", "GJC", "GJP", "GJ")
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
            elif k in keys:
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

    def stage3(text: str, dof: int) -> float:
        vals = []
        for line in text.splitlines():
            if line.startswith(f"N3 dof{dof} min="):
                vals = [float(line.split("min=")[1].split()[0]),
                        float(line.split("max=")[1])]
                break
        assert len(vals) == 2
        return max(vals, key=abs)

    # 阶段 1~3：水平偏心活跃，逐行同源互核
    sump, _ = run_exe("psc_lateral_couple.dat", dat(True))
    c_text = sump.read_text(encoding="utf-8")
    rows = parse_rows(section_lines(c_text))
    check("三阶段×两单元输出 6 行完整水平/扭转列",
          len(rows) == 6 and all(
              abs(float(r["EIZC"]) - EIZC) < 1e-1
              and abs(float(r["EIZP"]) - EIZP) < 1e-1
              and abs(float(r["EIZ"]) - EIZ_COMB) < 1e-1
              and abs(float(r["GJC"]) - GJC) < 1e-1
              and abs(float(r["GJP"]) - GJP) < 1e-1
              and abs(float(r["GJ"]) - GJ_COMB) < 1e-1
              and abs(float(r["GJP"]) - (float(r["EIYP"]) + float(r["EIZP"]))) < 1e-1
              and r["T"] == "1:1"
              for r in rows.values()))

    uy = F * L ** 3 / (3.0 * EIZ_COMB)
    theta = T * L / GJ_COMB
    got_uy, got_theta = stage3(c_text, 2), stage3(c_text, 4)
    check("阶段 2 水平位移命中闭式 Fy·L³/(3·EIz_comb)",
          abs(got_uy - uy) < 1e-5 * abs(uy), f"got={got_uy:.9g} want={uy:.9g}")
    check("阶段 3 扭转角命中闭式 T·L/GJ_comb",
          abs(got_theta - theta) < 1e-5 * abs(theta),
          f"got={got_theta:.9g} want={theta:.9g}")

    # COUPLE=0 对照：纯混凝土闭式，无 section stiffness 段
    p_sum, _ = run_exe("psc_lateral_plain.dat", dat(False))
    p_text = p_sum.read_text(encoding="utf-8")
    check("COUPLE=0 水平位移命中纯混凝土闭式且零污染",
          SECTION not in p_text
          and abs(stage3(p_text, 2) - F * L ** 3 / (3.0 * EIZC)) < 1e-5 * abs(F * L ** 3 / (3.0 * EIZC)))

    # 生命周期：放张 → 水平/扭转列消失；重新激活 → 恢复
    life = ("2 COUPLE=1 PRESTRESS_OFF=1:1\n"
            "3 COUPLE=1 PRESTRESS_ON=1:1\n")
    life_dat = (HEAD + "*STAGE\n1 ACTIVE=1,2 COUPLE=1 "
                + f"PRESTRESS=1-2:P=900000:E={EZ}:EY={EY}:AP={AP}:EP={EP}\n"
                + life + "*END\n")
    l_sum, _ = run_exe("psc_lateral_lifecycle.dat", life_dat)
    lrows = parse_rows(section_lines(l_sum.read_text(encoding="utf-8")))
    check("放张阶段不写水平/扭转列（B-6b 逐字节列序），重激活恢复",
          "EIZP" not in lrows[(2, 1)] and "GJP" not in lrows[(2, 1)]
          and abs(float(lrows[(2, 1)]["EIY"]) - EIYC) < 1e-1
          and "EIZP" in lrows[(3, 1)]
          and abs(float(lrows[(3, 1)]["EIZP"]) - EIZP) < 1e-1
          and abs(float(lrows[(3, 1)]["GJP"]) - GJP) < 1e-1)

    # EYPROFILE：分段线性积分均值 ⟨ey²⟩=(0.04+0.08+0.16)/3
    yp = "0.2,0.4,0.2"
    y2avg = (0.2 ** 2 + 0.2 * 0.4 + 0.4 ** 2) / 3.0
    yp_sum, _ = run_exe("psc_lateral_eyprofile.dat", dat(
        True, ps_override=f"PRESTRESS=1-2:P=900000:E=0:EYPROFILE={yp}:AP={AP}:EP={EP}"))
    yprows = parse_rows(section_lines(yp_sum.read_text(encoding="utf-8")))
    check("EYPROFILE 分段线性积分均值命中闭式",
          abs(float(yprows[(1, 1)]["EIZP"]) - EAP * y2avg) < 1e-1
          and abs(float(yprows[(1, 1)]["GJP"]) - EAP * y2avg) < 1e-1
          and abs(float(yprows[(1, 1)]["EIYP"])) < 1e-6)

    # 负向突变：非法输入显式拒绝
    bad = {
        "EY 无 COUPLE=1": dat(False, ps_override=(
            f"PRESTRESS=1-2:P=900000:E={EZ}:EY={EY}:AP={AP}:EP={EP}")),
        "EY 无 AP/EP": dat(True, ps_override=f"PRESTRESS=1-2:P=900000:E={EZ}:EY={EY}"),
        "EY 与 EYPROFILE 并存": dat(True, ps_override=(
            f"PRESTRESS=1-2:P=900000:E={EZ}:EY={EY}:EYPROFILE={yp}:AP={AP}:EP={EP}")),
        "EYPROFILE 点数不符": dat(True, ps_override=(
            f"PRESTRESS=1-2:P=900000:E={EZ}:EYPROFILE=0.2,0.4:AP={AP}:EP={EP}")),
        "EYPROFILE 含非有限值": dat(True, ps_override=(
            f"PRESTRESS=1-2:P=900000:E={EZ}:EYPROFILE=0.2,nan,0.2:AP={AP}:EP={EP}")),
        "EYPROFILE 重复给出": dat(True, ps_override=(
            f"PRESTRESS=1-2:P=900000:E={EZ}:EYPROFILE={yp}:EYPROFILE={yp}:AP={AP}:EP={EP}")),
        "EY 非有限": dat(True, ps_override=(
            f"PRESTRESS=1-2:P=900000:E={EZ}:EY=inf:AP={AP}:EP={EP}")),
    }
    for name, content in bad.items():
        _, r = run_exe("psc_lateral_bad.dat", content, expect_ok=False)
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
        c_abi_sum = bindir / "psc_lateral_cabi_summary.txt"
        diag = ctypes.c_char_p()
        rc = lib.fem_eigen_c_solve_3d(str(bindir / "psc_lateral_couple.dat").encode(),
                                      str(c_abi_sum).encode(), ctypes.byref(diag))
        if diag.value:
            lib.fem_eigen_c_free_string(diag)
        check("C ABI v1.1 求解成功", rc == 0)
        sec_exe = section_lines(c_text)
        sec_cabi = section_lines(c_abi_sum.read_text(encoding="utf-8"))
        check("C ABI 与 exe 的 section stiffness 段逐字节一致",
              bool(sec_exe) and sec_exe == sec_cabi, f"{len(sec_exe)} 行")

    print(f"\nB-6c COUPLE=1 水平/扭转协同 CTest: {len(fails)} 失败")
    return 1 if fails else 0


if __name__ == "__main__":
    raise SystemExit(main())
