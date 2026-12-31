"""B-6d 内核主线 CTest：*STAGE BOND=1 粘结滑移—开裂本构耦合。

独立 Python 参考实现（numpy Gauss 纤维 + 2 单元 Euler-Bernoulli FE +
固定点迭代，不调用内核）逐项锚定：
- 阶段 1 张拉偏心束的开裂纤维比 ρcr、滑移 s、传递效率 η；
- 阶段 2 外载下逐单元 ρcr / s / η / EAP_EFF / EIY 与位移；
- 双线性 bond-slip η=1 / (su−s)/(su−s0) / 0 三段各自命中；
- 生命周期（PRESTRESS_OFF 阶段无组合束 → 无 bond slip 行）；
- 默认 BOND=0 零污染与 10 项负向输入拒绝；
- C ABI v1.1 与 exe 的 stage bond slip 段逐字节一致。
"""

from __future__ import annotations

import argparse
import ctypes
import subprocess
from pathlib import Path

SECTION = "stage bond slip"
SEC_SECTION = "stage section stiffness"
E = 3.0e10
A = 0.18
IY = 0.004
IZ = 0.6
G = 1.25e10
FT = 2.0e6
L = 4.0
LE = L / 2.0
AP = 0.002
EP = 1.95e11
ECC = -0.4
P0 = 900000.0
PLOAD = 200000.0
LB = 0.8
S0 = 0.0005
SU = 0.004
EAP = EP * AP
EIYP = EAP * ECC * ECC
SIGMAP = P0 / AP

HEAD = f"""# psc_bond_slip_probe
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


def dat(bond: bool = True, *, extra_stages: str = "", ps: str = PS_KW,
        loadext: str = str(PLOAD), bond_kw: str = BOND_KW) -> str:
    kw = (bond_kw + " ") if bond else ""
    s = HEAD + f"*STAGE\n1 ACTIVE=1,2 COUPLE=1 {kw}{ps}\n"
    s += f"2 COUPLE=1 {kw}" + ("" if bond else ps) + "\n"
    if extra_stages:
        s += extra_stages
    s += "*STAGE_LOAD\n2 NODE=3 DOF=3 VALUE=" + loadext + "\n"
    return s + "*END\n"


def section_lines(text: str, section: str) -> list[str]:
    lines, active = [], False
    for line in text.splitlines():
        if line.strip() == section:
            active = True
            continue
        if active:
            if line.startswith("STAGE") and " E" in line:
                lines.append(line)
            else:
                break
    return lines


def parse_rows(lines: list[str]) -> dict[tuple[int, int], dict[str, float | str]]:
    out: dict[tuple[int, int], dict[str, float | str]] = {}
    for line in lines:
        toks = line.split()
        st = int(toks[0].replace("STAGE", ""))
        eid = int(toks[1].replace("E", ""))
        vals: dict[str, float | str] = {}
        for tok in toks[2:]:
            k, sep, v = tok.partition("=")
            if not sep:
                continue
            if k in ("T",):
                vals[k] = v
            elif k in ("ITER", "CONV"):
                vals[k] = float(v)
            else:
                vals[k] = float(v)
        out[(st, eid)] = vals
    return out


# ---- 独立参考实现：4 点 Gauss 纤维 + 2 单元 FE + 固定点（纯标准库）----
# 内核 nfz=4、nfy=8 且本算例 kz=0，故 ρcr 只取决于 z 向 4 点 Gauss 权重。
_GX = (0.8611363115940526, 0.3399810435848563,
       -0.3399810435848563, -0.8611363115940526)
_GW = (0.3478548451374538, 0.6521451548625461,
       0.6521451548625461, 0.3478548451374538)
_B = (12.0 * IY / A) ** 0.5
_Z4 = [0.5 * _B * x for x in _GX]
_AREA4 = [0.5 * A * w for w in _GW]   # Σwy=2 ⇒ Σ_AREA4 = A


def cracked_ratio(eps0: float, ky: float) -> float:
    """混凝土受拉纤维开裂面积比（CONCRETE: Eε>ft → σ=Et=0）。"""
    return sum(a for z, a in zip(_Z4, _AREA4)
               if eps0 + ky * z > 0.0 and E * (eps0 + ky * z) > FT) / A


def bilinear(s: float) -> float:
    if s <= S0:
        return 1.0
    if s >= SU:
        return 0.0
    return (SU - s) / (SU - S0)


def kl4(ei: float, le: float = LE) -> list[list[float]]:
    """内核 [w1, θy1, w2, θy2] 局部刚度（EI 绕 y）。"""
    k = ei / le ** 3
    return [
        [12 * k, -6 * k * le, -12 * k, -6 * k * le],
        [-6 * k * le, 4 * k * le ** 2, 6 * k * le, 2 * k * le ** 2],
        [-12 * k, 6 * k * le, 12 * k, 6 * k * le],
        [-6 * k * le, 2 * k * le ** 2, 6 * k * le, 4 * k * le ** 2],
    ]


def matvec(K: list[list[float]], v: list[float]) -> list[float]:
    return [sum(K[i][j] * v[j] for j in range(4)) for i in range(4)]


def solve4(K: list[list[float]], F: list[float]) -> list[float]:
    """4×4 列主元高斯消元（纯标准库，避免 CI numpy 依赖）。"""
    A = [list(K[i]) + [F[i]] for i in range(4)]
    for c in range(4):
        p = max(range(c, 4), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        for j in range(c, 5):
            A[c][j] /= piv
        for r in range(4):
            if r == c:
                continue
            f = A[r][c]
            for j in range(c, 5):
                A[r][j] -= f * A[c][j]
    return [A[i][4] for i in range(4)]


def solve_fe(eta: tuple[float, float]):
    """2 单元悬臂 (w2,θ2,w3,θ3) 求解；返回全节点位移与两单元局部变形。"""
    e_i = [E * IY + eta[i] * EIYP for i in range(2)]
    k1 = kl4(e_i[0])
    k2 = kl4(e_i[1])
    # 未知 DOF (w2,θ2,w3,θ3)：单元 1 贡献 j 端块到 (0:2,0:2)，
    # 单元 2 的 [w1,θ1,w2,θ2] 直接对应 (0:2,2:4)。
    K = [[0.0] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            K[i][j] += k2[i][j]
            if i >= 2 and j >= 2:
                K[i - 2][j - 2] += k1[i][j]
    u = solve4(K, [0.0, 0.0, PLOAD, 0.0])
    return u, ([0.0, 0.0, u[0], u[1]], [u[0], u[1], u[2], u[3]])


def reference_fixed_point() -> tuple[list[dict[str, float]], list[float]]:
    eta = [1.0, 1.0]
    omega = 0.25
    prev = 1e300
    kl0 = kl4(E * IY)
    for _ in range(80):
        u, ulocs = solve_fe((eta[0], eta[1]))
        q0 = [matvec(kl0, d) for d in ulocs]
        max_chg = 0.0
        new_eta = list(eta)
        for i in range(2):
            ky0 = -q0[i][1] / (E * IY)
            ky1 = q0[i][3] / (E * IY)
            rho = 0.5 * (cracked_ratio(0.0, ky0) + cracked_ratio(0.0, ky1))
            s = LB * rho * (SIGMAP / EP)
            target = bilinear(s)
            nv = (1.0 - omega) * eta[i] + omega * target
            max_chg = max(max_chg, abs(nv - eta[i]))
            new_eta[i] = nv
        if max_chg > prev * 0.9 and omega > 0.05:
            omega *= 0.5
        prev = max_chg
        eta = new_eta
        if max_chg <= 1e-8:
            break
    u, ulocs = solve_fe((eta[0], eta[1]))
    q0 = [matvec(kl0, d) for d in ulocs]
    final = []
    for i in range(2):
        ky0 = -q0[i][1] / (E * IY)
        ky1 = q0[i][3] / (E * IY)
        rho = 0.5 * (cracked_ratio(0.0, ky0) + cracked_ratio(0.0, ky1))
        s = LB * rho * (SIGMAP / EP)
        final.append({"rho": rho, "slip": s, "eta": eta[i],
                      "eap_eff": eta[i] * EAP,
                      "eiyp_eff": eta[i] * EIYP,
                      "eiy": E * IY + eta[i] * EIYP,
                      "eiy_target": bilinear(s)})
    return final, u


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

    def run_exe(name: str, content: str, expect_ok: bool = True):
        datp = bindir / name
        datp.write_text(content, encoding="utf-8")
        r = subprocess.run([str(exe), str(datp)], capture_output=True, text=True,
                           timeout=120)
        if expect_ok and r.returncode != 0:
            raise RuntimeError(f"{exe.name} failed: {r.stderr.strip()}")
        return datp.with_name(datp.stem + "_summary.txt"), r

    base_sum, _ = run_exe("psc_bond_slip_probe.dat", dat(loadext=str(PLOAD)))
    base_text = base_sum.read_text(encoding="utf-8")
    rows = parse_rows(section_lines(base_text, SECTION))
    sec_rows = parse_rows(section_lines(base_text, SEC_SECTION))
    check("两阶段×两单元输出 4 行粘结滑移明细",
          len(rows) == 4 and all(r.get("T") == "1:1" for r in rows.values()))
    check("每行均收敛 CONV=1 且 ITER>=1",
          all(r.get("CONV") == 1.0 and r.get("ITER", 0) >= 1
              for r in rows.values()))

    ref, u_ref = reference_fixed_point()
    for i in (1, 2):
        r = rows[(2, i)]
        e = ref[i - 1]
        check(f"阶段 2 E{i} ρcr 命中独立 Gauss 纤维锚点",
              abs(float(r["RHOCR"]) - e["rho"]) < 1e-9,
              f"got={float(r['RHOCR']):.9g} want={e['rho']:.9g}")
        check(f"阶段 2 E{i} SLIP 命中 s=Lb·ρcr·σp/Ep",
              abs(float(r["SLIP"]) - e["slip"]) < 1e-10,
              f"got={float(r['SLIP']):.9g} want={e['slip']:.9g}")
        check(f"阶段 2 E{i} ETA 与双线性 bond-slip 自洽",
              abs(float(r["ETA"]) - e["eiy_target"]) < 1e-6,
              f"got={float(r['ETA']):.9g} want={e['eiy_target']:.9g}")
        check(f"阶段 2 E{i} EAP_EFF/EIYP_EFF/EIY 命中独立固定点",
              abs(float(r["EAP_EFF"]) - e["eap_eff"]) < 1e-3
              and abs(float(r["EIYP_EFF"]) - e["eiyp_eff"]) < 1e-3
              and abs(float(r["EIY"]) - e["eiy"]) < 1e-3,
              f"EIY got={float(r['EIY']):.9g} want={e['eiy']:.9g}")
        sr = sec_rows[(2, i)]
        check(f"阶段 2 E{i} 与 stage section stiffness 逐列同源",
              abs(float(sr["EAP"]) - float(r["EAP_EFF"])) < 1e-3
              and abs(float(sr["EIYP"]) - float(r["EIYP_EFF"])) < 1e-3
              and abs(float(sr["EIY"]) - float(r["EIY"])) < 1e-3
              and abs(float(sr["EA"]) - float(r["EA"])) < 1e-3)

    # 位移闭式锚点：阶段 2 端位移由独立 FE 给出
    lo = hi = None
    for line in base_text.splitlines():
        if line.startswith("N3 dof3 min=") and lo is None:
            lo = float(line.split("min=")[1].split()[0])
            hi = float(line.split("max=")[1])
    check("阶段 2 端位移命中独立耦合 FE 解",
          lo is not None and hi is not None
          and abs(hi - u_ref[2]) < 1e-5 * abs(u_ref[2]),
          f"got={hi} want={u_ref[2]:.9g}")

    # 未开裂阶段：滑移为 0、η=1（不臆造折减）
    check("阶段 1 张拉态 SLIP<s0 时 ETA=1、EAP_EFF=EAP（不臆造折减）",
          all(float(rows[(1, i)]["SLIP"]) < S0
              and abs(float(rows[(1, i)]["ETA"]) - 1.0) < 1e-12
              and abs(float(rows[(1, i)]["EAP_EFF"]) - EAP) < 1e-3
              for i in (1, 2)))

    # 三段 bond-slip：s0=0.0005、su=0.004；s 随 LB/外载单调变化
    s_small, _ = run_exe("psc_bond_small.dat",
                         dat(loadext=str(PLOAD),
                             ps=f"PRESTRESS=1-2:P=90000:E={ECC}:AP={AP}:EP={EP}"))
    s_rows = parse_rows(section_lines(s_small.read_text(encoding="utf-8"), SECTION))
    check("低预应力 σp 使滑移低于 s0 时 η=1",
          all(float(s_rows[(2, i)]["SLIP"]) < S0
              and abs(float(s_rows[(2, i)]["ETA"]) - 1.0) < 1e-9
              for i in (1, 2)))
    s_big, _ = run_exe("psc_bond_big.dat",
                       dat(loadext=str(PLOAD * 6),
                           bond_kw=f"BOND=1 BONDL=5 BONDS0={S0} BONDSU={SU}"))
    b_rows = parse_rows(section_lines(s_big.read_text(encoding="utf-8"), SECTION))
    check("滑移超过 su 时完全退粘 η=0",
          abs(float(b_rows[(2, 1)]["SLIP"])) > SU
          and abs(float(b_rows[(2, 1)]["ETA"])) < 1e-9
          and abs(float(b_rows[(2, 1)]["EAP_EFF"])) < 1e-3)

    # 生命周期：放张阶段无活跃组合束 → 不输出 bond slip 行
    life = dat(extra_stages="3 COUPLE=1 PRESTRESS_OFF=1:1\n", loadext=str(PLOAD))
    l_sum, _ = run_exe("psc_bond_lifecycle.dat", life)
    l_rows = parse_rows(section_lines(l_sum.read_text(encoding="utf-8"), SECTION))
    check("PRESTRESS_OFF 阶段无活跃组合束时不输出 bond slip 行",
          all(k[0] != 3 for k in l_rows))

    # 零污染：BOND=0 不输出新段
    plain_sum, _ = run_exe("psc_bond_plain.dat", dat(False, loadext=str(PLOAD)))
    check("BOND=0 时零污染（无 stage bond slip 段）",
          SECTION not in plain_sum.read_text(encoding="utf-8"))

    # 负向突变：非法输入显式拒绝
    bad = {
        "BOND=1 无 COUPLE": dat().replace("COUPLE=1 ", "COUPLE=0 "),
        "BONDL=0": dat().replace(f"BONDL={LB}", "BONDL=0"),
        "BONDS0>=BONDSU": dat().replace(f"BONDS0={S0}", f"BONDS0={SU}"),
        "未开 BOND 给 BONDL": dat(False).replace("COUPLE=1 ", "COUPLE=1 BONDL=0.8 ", 1),
        "无 MATFT": dat().replace(f" MATFT={FT}", ""),
        "MATKIND=ELASTIC": dat().replace("MATKIND=CONCRETE", "MATKIND=ELASTIC"),
        "BOND=2": dat().replace("BOND=1", "BOND=2"),
        "BONDS0<=0": dat().replace(f"BONDS0={S0}", "BONDS0=0"),
        "BOND 与徐变 DPHI": dat().replace("2 COUPLE=1 " + BOND_KW,
                                          "2 COUPLE=1 " + BOND_KW + " DPHI=0.1"),
        "BOND 无 AP/EP 束": dat().replace(f":AP={AP}:EP={EP}", ""),
    }
    for name, content in bad.items():
        if name == "BOND 无 AP/EP 束":
            # COUPLE=1 入口先报缺 AP/EP；仍须非零退出
            pass
        _, r = run_exe("psc_bond_bad.dat", content, expect_ok=False)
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
        c_abi_sum = bindir / "psc_bond_cabi_summary.txt"
        diag = ctypes.c_char_p()
        rc = lib.fem_eigen_c_solve_3d(str(bindir / "psc_bond_slip_probe.dat").encode(),
                                      str(c_abi_sum).encode(), ctypes.byref(diag))
        if diag.value:
            lib.fem_eigen_c_free_string(diag)
        check("C ABI v1.1 求解成功", rc == 0)
        ex_lines = section_lines(base_text, SECTION)
        ca_lines = section_lines(c_abi_sum.read_text(encoding="utf-8"), SECTION)
        check("C ABI 与 exe 的 bond slip 段逐字节一致",
              bool(ex_lines) and ex_lines == ca_lines, f"{len(ex_lines)} 行")

    print(f"\nB-6d BOND=1 CTest: {len(fails)} 失败")
    return 1 if fails else 0


if __name__ == "__main__":
    raise SystemExit(main())
