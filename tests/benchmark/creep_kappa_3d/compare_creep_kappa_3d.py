#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第 48 项 CTest：B2c dφ-κ0 龄期松弛耦合（离线解析锚点）。

口径：
  * K0COUPLE=1 时 φκ(t)=φ0·((t−tκ)/(βH+t−tκ))^power，
    Eeff(t)=E/(1+χ·φκ(t))；旧 DPHI 等效荷载关闭，避免双计。
  * κ0 等效固端矩与装配刚度共用 Eeff，自由弯曲仍满足 χφ 消去自平衡。
  * 两步闭式：θ(t)=κ0·L + M·L/(E·I)·(1+χ·φκ(t))。
  * 未开耦合仍走旧 Δφ 口径，冻结证据逐值锚定 opt-in 边界。
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
FE_ROOT = HERE.parents[2]
RESULTS: list[tuple[bool, str, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((bool(ok), name, detail))
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  {detail}" if detail else ""))


def close(a: float, b: float, rel: float = 1e-8, abs_: float = 1e-10) -> bool:
    return math.isclose(a, b, rel_tol=rel, abs_tol=abs_)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(text: str) -> dict:
    out: dict = {"stages": {}, "u": {}, "eeff": {}, "converged": False}
    section = ""
    for line in text.splitlines():
        if line == "[STAGE]":
            section = "stage"
            continue
        if line == "[U]":
            section = "u"
            continue
        if line == "[EEFF]":
            section = "eeff"
            continue
        if line == "[END]":
            section = ""
            continue
        if line.startswith("CONVERGED="):
            out["converged"] = line.split()[0].split("=")[1] == "1"
            continue
        if not line.strip() or line.startswith("#"):
            continue
        tok = line.split()
        if section == "stage":
            sid = int(tok[0])
            out["stages"][sid] = {
                kv.split("=")[0]: float(kv.split("=")[1])
                for kv in tok[1:] if "=" in kv
            }
        elif section == "u":
            out["u"][(int(tok[0]), int(tok[1]), int(tok[2]))] = float(tok[3])
        elif section == "eeff":
            sid, eid = int(tok[0]), int(tok[1])
            out["eeff"][(sid, eid)] = {
                kv.split("=")[0]: float(kv.split("=")[1])
                for kv in tok[2:] if "=" in kv
            }
    return out


def probe(bin_dir: Path, dat: Path, out: Path) -> subprocess.CompletedProcess:
    exe = bin_dir / "creep_kappa_probe.exe"
    if not exe.exists():
        exe = bin_dir / "creep_kappa_probe"
    return subprocess.run([str(exe), str(dat), str(out)],
                          capture_output=True, text=True, timeout=120)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--cases", required=True)
    ap.add_argument("--reference", required=True)
    args = ap.parse_args()
    bin_dir, cases, ref = Path(args.bin), Path(args.cases), Path(args.reference)
    doc = json.loads((ref / "creep_kappa_3d.json").read_text(encoding="utf-8"))
    m = doc["model"]

    dt2 = m["t2"] - m["t0"]
    phi2 = m["phi0"] * (dt2 / (m["betaH"] + dt2)) ** m["power"]
    thetaM1 = m["M"] * m["L"] / (m["E"] * m["I"])
    theta_couple2 = m["kappa0"] * m["L"] + thetaM1 * (1.0 + m["chi"] * phi2)
    theta_off2 = m["kappa0"] * m["L"] + thetaM1 * (1.0 + phi2)
    eeff2 = m["E"] / (1.0 + m["chi"] * phi2)

    got: dict[str, dict] = {}
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for stem in ("k0_couple", "k0_only", "k0_off"):
            frozen = ref / f"{stem}.txt"
            check(f"冻结证据存在：{stem}.txt", frozen.exists())
            if not frozen.exists():
                continue
            check(f"冻结哈希未漂移：{stem}.txt",
                  sha256(frozen) == doc["frozen_sha256"][f"{stem}.txt"])
            out = tmp / f"{stem}.txt"
            cp = probe(bin_dir, cases / f"{stem}.dat", out)
            check(f"{stem} 探针成功", cp.returncode == 0, cp.stderr.strip()[:120])
            if cp.returncode != 0:
                continue
            check(f"{stem} 逐字节复现冻结证据", out.read_bytes() == frozen.read_bytes())
            got[stem] = parse(out.read_text(encoding="utf-8"))
            check(f"{stem} 两阶段均收敛",
                  got[stem]["converged"] and len(got[stem]["stages"]) == 2)

    c = got.get("k0_couple")
    if c:
        check("耦合阶段1端转角 = κ0L + ML/EI",
              close(c["u"].get((1, 2, 6), 0.0),
                    m["kappa0"] * m["L"] + thetaM1, 1e-9),
              f"got={c['u'].get((1, 2, 6)):.9g}")
        check("耦合阶段2端转角 = 两步解析解",
              close(c["u"].get((2, 2, 6), 0.0), theta_couple2, 1e-9),
              f"want={theta_couple2:.9g} got={c['u'].get((2, 2, 6)):.9g}")
        check("κ0 自由项不随龄期漂移（χφ 消去自平衡）",
              close(c["u"].get((1, 2, 6), 0.0) - c["u"].get((2, 2, 6), 0.0),
                    -thetaM1 * m["chi"] * phi2, 1e-9))
        e1 = c["eeff"].get((1, 1), {})
        e2 = c["eeff"].get((2, 1), {})
        check("阶段1 φκ=0、Eeff=E",
              close(e1.get("PHI", -1), 0.0, abs_=1e-12)
              and close(e1.get("EEFF", 0), m["E"], 1e-12))
        check("阶段2 φκ 命中龄期闭式",
              close(e2.get("PHI", -1), phi2, 1e-9),
              f"want={phi2:.9g} got={e2.get('PHI')}")
        check("阶段2 Δφκ = φκ(t2)−φκ(t1)",
              close(e2.get("DPHI", -1), phi2, 1e-9))
        check("阶段2 Eeff = E/(1+χφκ)",
              close(e2.get("EEFF", 0), eeff2, 1e-9),
              f"want={eeff2:.9g} got={e2.get('EEFF')}")
        check("φκ 单调且 Eeff 为正（数值稳定）",
              0.0 <= e1.get("PHI", -1) <= e2.get("PHI", -1) <= m["phi0"]
              and e2.get("EEFF", 0) > 0.0)

    k = got.get("k0_only")
    if k:
        check("仅 κ0：两阶段端转角同为 κ0L",
              close(k["u"].get((1, 2, 6), 0.0), 0.1, 1e-9)
              and close(k["u"].get((2, 2, 6), 0.0), 0.1, 1e-9))
        ke = k["eeff"].get((2, 1), {})
        check("仅 κ0：Eeff 仍随 φκ 变化但自平衡不被改写",
              close(ke.get("EEFF", 0), eeff2, 1e-9))

    o = got.get("k0_off")
    if o:
        check("未开 K0COUPLE：阶段2仍走旧 Δφ 口径",
              close(o["u"].get((2, 2, 6), 0.0), theta_off2, 1e-9),
              f"want={theta_off2:.9g} got={o['u'].get((2, 2, 6)):.9g}")
        check("未开 K0COUPLE：Eeff 保持原 creepPhi 口径",
              close(o["eeff"].get((2, 1), {}).get("EEFF", 0), m["E"], 1e-12))

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for stem, token in (
            ("k0_bad_time", "龄期单调不减"),
            ("k0_bad_no_k0", "K0COUPLE=1"),
            ("k0_bad_age", "K0T"),
        ):
            cp = probe(bin_dir, cases / f"{stem}.dat", tmp / f"{stem}.txt")
            check(f"{stem} 显式拒绝",
                  cp.returncode != 0 and token in (cp.stderr + cp.stdout),
                  (cp.stderr + cp.stdout).strip()[:120])

    hpp = "".join((FE_ROOT / "include" / "fem" / n).read_text(encoding="utf-8")
                  for n in ("fem_3d.hpp", "fem_3d_model.hpp", "fem_3d_solve.hpp",
                            "fem_3d_modal.hpp", "fem_3d_stages.hpp",
                            "fem_3d_live.hpp", "fem_3d_input.hpp"))  # 2026-12-28 拆分后聚合读
    nl = "".join((FE_ROOT / "include" / "fem" / n).read_text(encoding="utf-8")
                 for n in ("fem_3d_nl.hpp", "fem_3d_nl_cr.hpp",
                           "fem_3d_nl_solve.hpp", "fem_3d_nl_sensitivity.hpp",
                           "fem_3d_nl_bridge.hpp", "fem_3d_nl_decon.hpp"))  # 2026-12-28 拆分后聚合读
    cml = (FE_ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    check("内核解析 K0COUPLE/K0T", "K0COUPLE=" in hpp and "K0T=" in hpp)
    check("唯一 Eeff 入口供 κ0 固端矩与装配共用",
          "effectiveModulus3D(m, e)" in hpp
          and "double m0z = ed.Eeff * ed.Iz * ed.k0z" in nl)
    check("耦合开启时旧 DPHI 荷载关闭（不双计）",
          "m.k0CreepCouple ? 0.0" in hpp and "m.k0CreepCouple ? 0.0" in nl)
    check("耦合但无 κ0 单元显式拒绝", "K0COUPLE=1 要求至少有一个 BEAM" in hpp)
    check("creep_kappa_probe 已编译", "fem_add_executable(creep_kappa_probe" in cml)
    check("第 48 项 CTest 已注册", "creep_kappa_3d_benchmark" in cml)

    bad = [r for r in RESULTS if not r[0]]
    print(f"\nB2c 龄期耦合基准：{len(RESULTS) - len(bad)}/{len(RESULTS)} 通过")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
