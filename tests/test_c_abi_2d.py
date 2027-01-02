#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""C ABI v1.2 CTest：fem_eigen_c_solve_2d 2D 线性进程内求解。

钉死：
- DLL 与 example_mixed.exe 同一内核入口（readModel2D + solveModel2D +
  elementForces2D + writeResult），产出 <stem>.result 逐字节一致；
- 诊断 JSON 结构化键（kind/solver/nodes/elements/dofs/max_abs_disp）；
- ABI 主版本不变（1）与语义版本 1.2.0；
- 负向：dat 缺失 → 2；NULL dat_path → 1；空串 result_path → 1；
  异常不越界（畸形输入走错误码，不崩溃）。
"""

from __future__ import annotations

import argparse
import ctypes
import json
import subprocess
import tempfile
from pathlib import Path

DAT = """# c_abi_2d_probe: truss + beam 混合平面模型
*NODE
1 0.0 0.0
2 4.0 0.0
3 4.0 3.0
*ET
1 BEAM
2 TRUSS
*MP
1 E=2.06e11
2 E=2.06e11
*R
1 A=0.01 I=2e-5 WT=2e-5 WB=2e-5
2 A=0.005
*TYPE,1
*MAT,1
*REAL,1
*TYPE,2
*MAT,2
*REAL,2
*EN,1,1,2,1
*EN,2,2,3,2
*EN,3,1,3,2
*LOAD
3 3 -100000.0
*BOUNDARY
1 1-3 0.0
*END
"""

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
    exe = build / "example_mixed.exe"
    dll = build / "fem_eigen_c.dll"
    ok = True
    print("== C ABI v1.2 solve_2d surface ==")

    if not exe.is_file() or not dll.is_file():
        print("SKIP example_mixed.exe / fem_eigen_c.dll missing")
        return 0

    lib = ctypes.CDLL(str(dll))
    lib.fem_eigen_c_abi_version.restype = ctypes.c_int
    lib.fem_eigen_c_version_string.restype = ctypes.c_char_p
    lib.fem_eigen_c_solve_2d.argtypes = [
        ctypes.c_char_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_char_p)]
    lib.fem_eigen_c_solve_2d.restype = ctypes.c_int
    lib.fem_eigen_c_free_string.argtypes = [ctypes.c_char_p]
    lib.fem_eigen_c_free_string.restype = None

    ok &= check("ABI 主版本仍为 1（只增不改）",
                lib.fem_eigen_c_abi_version() == 1)
    ver = lib.fem_eigen_c_version_string().decode()
    ok &= check("语义版本升为 1.3.0", ver == "1.3.0", ver)

    with tempfile.TemporaryDirectory(prefix="cabi2d_") as td:
        work = Path(td)
        dat = work / "m.dat"
        dat.write_text(DAT, encoding="utf-8", newline="\n")
        # exe 主链路
        r = subprocess.run([str(exe), str(dat)], cwd=work,
                           capture_output=True, text=True, timeout=120)
        exe_res = work / "m.result"
        ok &= check("exe 产出 m.result", r.returncode == 0 and exe_res.is_file(),
                    f"rc={r.returncode}")
        # DLL 进程内
        diag = ctypes.c_char_p()
        rc = lib.fem_eigen_c_solve_2d(
            str(dat).encode(), str(work / "alt.result").encode(),
            ctypes.byref(diag))
        ok &= check("solve_2d 返回 FEM_EIGEN_C_OK", rc == 0, f"rc={rc}")
        alt_res = work / "alt.result"
        if rc == 0 and alt_res.is_file():
            ok &= check(".result 与 exe 逐字节一致",
                        exe_res.read_bytes() == alt_res.read_bytes(),
                        f"{exe_res.stat().st_size}B")
        if diag.value:
            d = json.loads(diag.value)
            lib.fem_eigen_c_free_string(diag)
            ok &= check("诊断 JSON 结构化键齐备",
                        d.get("kind") == "2d_linear"
                        and d.get("solver") == "SimplicialLDLT"
                        and d.get("nodes") == 3 and d.get("elements") == 3
                        and d.get("dofs") == 9
                        and isinstance(d.get("max_abs_disp"), (int, float))
                        and d.get("abi_version") == 1
                        and d.get("version") == "1.3.0",
                        str({k: d.get(k) for k in
                             ("kind", "nodes", "elements", "dofs")}))
        else:
            ok &= check("诊断 JSON 结构化键齐备", False, "diag 为空")

        # 默认输出路径 = <dat>.result（result_path 为 NULL）
        d2 = ctypes.c_char_p()
        rc2 = lib.fem_eigen_c_solve_2d(str(dat).encode(), None, ctypes.byref(d2))
        if d2.value:
            lib.fem_eigen_c_free_string(d2)
        ok &= check("result_path 为 NULL 时默认 <dat>.result",
                    rc2 == 0 and (work / "m.result").is_file())
        # 负向
        rc3 = lib.fem_eigen_c_solve_2d(
            str(work / "nope.dat").encode(),
            str(work / "x.result").encode(), None)
        ok &= check("dat 不存在返回 ERR_INPUT(2)", rc3 == 2, f"rc={rc3}")
        rc4 = lib.fem_eigen_c_solve_2d(None, str(work / "x.result").encode(), None)
        ok &= check("dat_path 为 NULL 返回 ERR_ARGUMENT(1)", rc4 == 1, f"rc={rc4}")
        rc5 = lib.fem_eigen_c_solve_2d(str(dat).encode(), b"", None)
        ok &= check("result_path 空串返回 ERR_ARGUMENT(1)", rc5 == 1, f"rc={rc5}")

    print("结果：" + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
