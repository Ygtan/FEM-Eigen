#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""C ABI v1.3 CTest：fem_eigen_c_solve_2d_stage 2D 施工阶段 + 疲劳退化明细。

钉死：
- DLL 与 example_stage.exe 默认主链同一内核入口（readModel2D +
  solveModel2DStages + formatStageResults2D），<stem>_stages.txt 逐字节一致；
- 模型带 *STAGE FATIGUE=1 + *FATIGUE2D 时，DLL 写出的
  <stem>.stage.fatigue.txt 与 exe --fatigue-detail 逐字节一致，且
  诊断 JSON 的 fatigue_stages / fatigue_rows / fatigue_max_damage 与
  明细行一致；
- 无疲劳模型：DLL 默认不写疲劳明细（fatigue_path=null）；显式给
  fatigue_path 时写出 ERROR=no_stage_fatigue，不摆零值行；
- ABI 主版本仍为 1，语义版本 1.3.0；
- 负向：dat 缺失 → 2；NULL dat_path → 1；空串 stages_path / fatigue_path → 1。
"""

from __future__ import annotations

import argparse
import ctypes
import json
import subprocess
import tempfile
from pathlib import Path

FATIGUE_DAT = """# c_abi_2d_stage_probe: 两单元简支梁，阶段 1 FATIGUE=1 D=0.5
*TITLE
c_abi_2d_stage
*NODE
1 0.0 0.0
2 5.0 0.0
3 10.0 0.0
*ET
1 BEAM
*MP
1 E=3.0e10
*R
1 A=0.18 I=0.0054 WT=0.09 WB=0.09
*TYPE,1
*MAT,1
*REAL,1
*EN,1,1,2
*EN,2,2,3
*BOUNDARY
1 1 0.0
1 2 0.0
3 2 0.0
*STAGE
1 ACTIVE=1-2 TIME=100 FATIGUE=1
2 TIME=200
*STAGE_LOAD
1 NODE=2 DOF=2 VALUE=-1000.0
*FATIGUE2D
SNC=120e6 M=3.0 NC=2e6
ELEM=1 DSIG=120e6 N=1e6
ELEM=2 DSIG=120e6 N=1e6
*END
"""

PLAIN_DAT = FATIGUE_DAT.replace(" FATIGUE=1", "").split("*FATIGUE2D")[0] + "*END\n"

PASS: list[str] = []
FAIL: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> bool:
    (PASS if ok else FAIL).append(name)
    print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    return ok


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    args = ap.parse_args()
    build = Path(args.bin)
    exe = build / "example_stage.exe"
    dll = build / "fem_eigen_c.dll"
    ok = True
    print("== C ABI v1.3 solve_2d_stage surface ==")

    if not exe.is_file() or not dll.is_file():
        print("SKIP example_stage.exe / fem_eigen_c.dll missing")
        return 0

    lib = ctypes.CDLL(str(dll))
    lib.fem_eigen_c_abi_version.restype = ctypes.c_int
    lib.fem_eigen_c_version_string.restype = ctypes.c_char_p
    lib.fem_eigen_c_last_error.restype = ctypes.c_char_p
    lib.fem_eigen_c_solve_2d_stage.argtypes = [
        ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p,
        ctypes.POINTER(ctypes.c_char_p)]
    lib.fem_eigen_c_solve_2d_stage.restype = ctypes.c_int
    lib.fem_eigen_c_free_string.argtypes = [ctypes.c_char_p]
    lib.fem_eigen_c_free_string.restype = None

    ok &= check("ABI 主版本仍为 1（只增不改）",
                lib.fem_eigen_c_abi_version() == 1)
    ver = lib.fem_eigen_c_version_string().decode()
    ok &= check("语义版本升为 1.3.0", ver == "1.3.0", ver)

    with tempfile.TemporaryDirectory(prefix="cabi2d_stage_") as td:
        work = Path(td)
        # ---------- 疲劳模型：先跑 exe 取基准输出字节 ----------
        dat = work / "fat.dat"
        dat.write_text(FATIGUE_DAT, encoding="utf-8", newline="\n")
        r = subprocess.run([str(exe), str(dat), "--fatigue-detail"], cwd=work,
                           capture_output=True, text=True, timeout=120)
        exe_stages = work / "fat_stages.txt"
        exe_fatigue = work / "fat.stage.fatigue.txt"
        ok &= check("exe 写出阶段结果与疲劳明细",
                    r.returncode == 0 and exe_stages.is_file()
                    and exe_fatigue.is_file(), f"rc={r.returncode}")
        exe_stages_bytes = exe_stages.read_bytes() if exe_stages.is_file() else b""
        exe_fatigue_bytes = exe_fatigue.read_bytes() if exe_fatigue.is_file() else b""
        ok &= check("exe 疲劳明细含 D=0.5 / E_EFF=15000000000",
                    b"DAMAGE_STAGE=0.5" in exe_fatigue_bytes
                    and b"E_EFF=15000000000" in exe_fatigue_bytes)

        # DLL 默认路径（写到同名文件，与上面保存的 exe 字节比对）
        diag = ctypes.c_char_p()
        rc = lib.fem_eigen_c_solve_2d_stage(
            str(dat).encode(), None, None, ctypes.byref(diag))
        ok &= check("solve_2d_stage 返回 FEM_EIGEN_C_OK", rc == 0, f"rc={rc}")
        dll_stages = work / "fat_stages.txt"
        dll_fatigue = work / "fat.stage.fatigue.txt"
        if rc == 0:
            ok &= check("_stages.txt 与 exe 逐字节一致",
                        dll_stages.is_file()
                        and dll_stages.read_bytes() == exe_stages_bytes,
                        f"{len(exe_stages_bytes)}B")
            ok &= check("疲劳明细与 exe --fatigue-detail 逐字节一致",
                        dll_fatigue.is_file()
                        and dll_fatigue.read_bytes() == exe_fatigue_bytes,
                        f"{len(exe_fatigue_bytes)}B")
        if diag.value:
            d = json.loads(diag.value)
            lib.fem_eigen_c_free_string(diag)
            ok &= check("诊断 JSON 结构化键齐备",
                        d.get("abi_version") == 1
                        and d.get("version") == "1.3.0"
                        and d.get("kind") == "2d_stage"
                        and d.get("solver") == "SimplicialLDLT"
                        and d.get("stages") == 2
                        and d.get("nodes") == 3 and d.get("elements") == 2
                        and d.get("fatigue_stages") == 1
                        and d.get("fatigue_rows") == 2
                        and abs(float(d.get("fatigue_max_damage", 0.0)) - 0.5)
                        < 1e-12
                        and d.get("stages_path") == str(work / "fat_stages.txt")
                        and d.get("fatigue_path")
                        == str(work / "fat.stage.fatigue.txt"),
                        str({k: d.get(k) for k in
                             ("kind", "stages", "fatigue_stages",
                              "fatigue_rows", "fatigue_max_damage")}))
        else:
            ok &= check("诊断 JSON 结构化键齐备", False, "diag 为空")

        # 显式路径：写出的阶段结果 / 疲劳明细仍与 exe 字节一致
        alt_stages = work / "alt" / "s.txt"
        alt_fatigue = work / "alt" / "f.txt"
        alt_stages.parent.mkdir()
        d2 = ctypes.c_char_p()
        rc2 = lib.fem_eigen_c_solve_2d_stage(
            str(dat).encode(), str(alt_stages).encode(),
            str(alt_fatigue).encode(), ctypes.byref(d2))
        if d2.value:
            lib.fem_eigen_c_free_string(d2)
        ok &= check("显式 stages_path / fatigue_path 写出",
                    rc2 == 0 and alt_stages.is_file() and alt_fatigue.is_file(),
                    f"rc={rc2}")
        if alt_stages.is_file() and alt_fatigue.is_file():
            ok &= check("显式路径：阶段结果与 exe 逐字节一致",
                        alt_stages.read_bytes() == exe_stages_bytes)
            ok &= check("显式路径：疲劳明细与 exe 逐字节一致",
                        alt_fatigue.read_bytes() == exe_fatigue_bytes)

        # ---------- 无疲劳模型：默认不写明细 ----------
        dat_plain = work / "plain.dat"
        dat_plain.write_text(PLAIN_DAT, encoding="utf-8", newline="\n")
        r2 = subprocess.run([str(exe), str(dat_plain)], cwd=work,
                            capture_output=True, text=True, timeout=120)
        exe_plain_stages = work / "plain_stages.txt"
        exe_plain_bytes = (exe_plain_stages.read_bytes()
                           if exe_plain_stages.is_file() else b"")
        plain_fatigue = work / "plain.stage.fatigue.txt"
        d3 = ctypes.c_char_p()
        rc3 = lib.fem_eigen_c_solve_2d_stage(
            str(dat_plain).encode(), None, None, ctypes.byref(d3))
        ok &= check("无疲劳模型：rc=0 且默认不写疲劳明细",
                    rc3 == 0 and r2.returncode == 0
                    and not plain_fatigue.exists())
        if d3.value:
            dj = json.loads(d3.value)
            lib.fem_eigen_c_free_string(d3)
            ok &= check("无疲劳诊断 fatigue_stages=0 / fatigue_path=null",
                        dj.get("fatigue_stages") == 0
                        and dj.get("fatigue_rows") == 0
                        and dj.get("fatigue_path") is None)
        if exe_plain_bytes and exe_plain_stages.is_file():
            ok &= check("无疲劳阶段结果与 exe 逐字节一致",
                        exe_plain_stages.read_bytes() == exe_plain_bytes)

        # 显式给 fatigue_path（无疲劳模型）：写 ERROR 段、不摆零值行
        explicit = work / "explicit_fatigue.txt"
        d4 = ctypes.c_char_p()
        rc4 = lib.fem_eigen_c_solve_2d_stage(
            str(dat_plain).encode(), None, str(explicit).encode(),
            ctypes.byref(d4))
        if d4.value:
            lib.fem_eigen_c_free_string(d4)
        ok &= check("无疲劳 + 显式路径 → ERROR=no_stage_fatigue 且无零值行",
                    rc4 == 0 and explicit.is_file()
                    and "ERROR=no_stage_fatigue" in explicit.read_text("utf-8")
                    and "DAMAGE_STAGE=" not in explicit.read_text("utf-8"))

        # 负向
        rc5 = lib.fem_eigen_c_solve_2d_stage(
            str(work / "nope.dat").encode(), None, None, None)
        ok &= check("dat 不存在返回 ERR_INPUT(2)", rc5 == 2, f"rc={rc5}")
        rc6 = lib.fem_eigen_c_solve_2d_stage(None, None, None, None)
        ok &= check("dat_path 为 NULL 返回 ERR_ARGUMENT(1)", rc6 == 1, f"rc={rc6}")
        rc7 = lib.fem_eigen_c_solve_2d_stage(str(dat).encode(), b"", None, None)
        ok &= check("stages_path 空串返回 ERR_ARGUMENT(1)", rc7 == 1, f"rc={rc7}")
        rc8 = lib.fem_eigen_c_solve_2d_stage(str(dat).encode(), None, b"", None)
        ok &= check("fatigue_path 空串返回 ERR_ARGUMENT(1)", rc8 == 1, f"rc={rc8}")

    print("结果：" + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
