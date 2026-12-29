#!/usr/bin/env python3
"""跨工具链的 `[STABILITY]` 离线重放比较（第 24 / 25 项 CTest 共用）。

仓库历史冻结证据由 `C:/msys64/mingw64/bin/g++.exe` 产出，③a 的两项新
证据由 `C:/msys64/ucrt64/bin/c++.exe` 产出。两者都是 GCC 16.2、
`-O3 -DNDEBUG`，但 CRT / libm 不同，实测 `[STABILITY]` 逐点行里：

| 字段 | 跨工具链表现 | 判据 |
|---|---|---|
| `STEP` / `ITER` / `CONVERGED` | 逐位一致 | 字符串严格相等 |
| `LAMBDA` / `CTRL` / `DS` / `PIVOT` | 末位 ~1e-13 相对漂移 | 相对差 `< 1e-9` |
| `RES`（Newton 残差） | 近零量，相对差失真；实测绝对差 ≤ 4e-3 N | 绝对差 `< 0.1 N` |
| 其余所有行（含段头 `STATE` / `[U]` / `[NEWTON]` 等） | 逐位一致 | 掩掉 `elapsed_ms` 后严格相等 |

冻结文件本身的字节**仍由各 benchmark 的 sha256 + 黄金值自洽判据锁死**，
本模块只放宽「用另一套工具链编译出的 exe 重放」这一步，不放宽任何物理
判据，也不允许路径步数、迭代数、收敛标志或非逐点输出发生任何变化。

用法：
    ok, detail = compare_replay(frozen_text, replay_text)
"""
from __future__ import annotations

import re

POINT_RE = re.compile(
    r"^I STEP=(\d+) LAMBDA=(\S+) CTRL=(\S+) RES=(\S+) "
    r"ITER=(\d+) DS=(\S+) PIVOT=(\S+) CONVERGED=(\d+)$"
)
TOL_REL = 1.0e-9       # LAMBDA / CTRL / DS / PIVOT 的相对容差
TOL_RES_ABS = 0.1       # RES 的绝对容差 (N)；物理量级判据另由各 benchmark 负责
_EXACT = (0, 4, 7)      # STEP / ITER / CONVERGED：字符串严格相等
_REL = (1, 2, 5, 6)    # LAMBDA / CTRL / DS / PIVOT：相对容差

# 一般数值输出文本（cable_solver 的 _cable.txt / _stability.txt）比对：
# 结构骨架必须一致，整数索引/迭代/状态字段精确相等，浮点字段按「打印精度
# 1 ULP + 1e-9 相对容差」判等；RES 类力残差沿用 0.1 N 绝对容差。
_NUM_RE = re.compile(
    r"(?<![A-Za-z_])[-+]?(?:(?:\d+(?:\.\d*)?)|(?:\.\d+))(?:[eE][-+]?\d+)?")
_KEY_RE = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*$")
_ELAPSED_RE = re.compile(r"elapsed_ms=[^\s,;]+")
_INT_TOKEN_RE = re.compile(r"^[+-]?\d+$")
_EXACT_INT_KEYS = frozenset({
    "STEP", "ITER", "CONVERGED", "NSTEP", "NPOINT", "NITER", "MAXITER",
    "CTRLNODE", "CTRLDOF", "NMODES", "NDOF", "STRAIN", "PSI", "REFACT",
    "KEYOPT", "MODE", "COUNT", "NVALUES",
})
_RES_KEYS = frozenset({"RES", "RES0", "RESFIRST", "RESLAST"})


def _mask(txt: str) -> str:
    return re.sub(r"elapsed_ms=[0-9.eE+-]+", "elapsed_ms=*", txt)


def _split(txt: str) -> tuple[str, list[tuple[str, ...]]]:
    """返回 (去掉逐点行后的文本, 逐点字段元组列表)。"""
    lines = _mask(txt).replace("\r\n", "\n").replace("\r", "\n").splitlines()
    body = "\n".join(ln for ln in lines if not ln.startswith("I STEP="))
    pts = [m.groups() for ln in lines
           if ln.startswith("I STEP=") and (m := POINT_RE.match(ln))]
    n_raw = sum(1 for ln in lines if ln.startswith("I STEP="))
    if len(pts) != n_raw:
        # 出现格式不符的逐点行：记为 -1 条，调用方会因行数不一致而失败
        pts.append(("MALFORMED",) * 8)
    return body, pts


def _rel(a: float, b: float) -> float:
    return abs(a - b) / max(abs(a), abs(b), 1e-30)


def compare_replay(frozen: str, got: str) -> tuple[bool, str]:
    """比较冻结输出与重放输出；返回 (是否通过, 诊断串)。"""
    fbody, fpts = _split(frozen)
    gbody, gpts = _split(got)
    if fbody != gbody:
        return False, "非逐点行（段头 / 结果段）不一致"
    if len(fpts) != len(gpts):
        return False, f"逐平衡点行数不一致: frozen={len(fpts)} replay={len(gpts)}"
    if not fpts:
        # 默认零污染 case 没有 [STABILITY] 段，走纯文本严格比较
        return True, "no [STABILITY] points; non-point text identical"
    for x, y in zip(fpts, gpts):
        for k in _EXACT:
            if x[k] != y[k]:
                return False, (f"STEP={x[0]} 字段索引 {k} 不一致: "
                               f"{x[k]} vs {y[k]}")
    worst_rel = 0.0
    for x, y in zip(fpts, gpts):
        for k in _REL:
            worst_rel = max(worst_rel, _rel(float(x[k]), float(y[k])))
    worst_res = max(abs(float(x[3]) - float(y[3])) for x, y in zip(fpts, gpts))
    detail = (f"{len(fpts)} points, worst rel={worst_rel:.3e}, "
              f"worst |dRES|={worst_res:.3e} N")
    if worst_rel >= TOL_REL:
        return False, f"路径字段超出相对容差: {detail}"
    if worst_res >= TOL_RES_ABS:
        return False, f"Newton 残差超出绝对容差: {detail}"
    return True, detail


def _ulp_of(token: str) -> float:
    """返回十进制打印文本末位的单位（ULP）。"""
    mant, _, exp_txt = token.lower().partition("e")
    exp = int(exp_txt) if exp_txt else 0
    decimals = len(mant.split(".", 1)[1]) if "." in mant else 0
    try:
        return 10.0 ** (exp - decimals)
    except OverflowError:
        return float("inf")


def _num_tol(a: float, b: float, tok_a: str, tok_b: str, key: str | None) -> float:
    ulp = max(_ulp_of(tok_a), _ulp_of(tok_b))
    if key in _RES_KEYS:
        return max(0.1, ulp)
    if key and key.lower().endswith("_err"):
        return max(1.0e-6, ulp)
    return max(ulp, 1.0e-9 * max(abs(a), abs(b)), 1.0e-12)


def compare_numeric_output(frozen: str, got: str) -> tuple[bool, str]:
    """逐行比对稳定性/非线性文本输出，允许浮点末位舍入差异。

    适用于 ``cable_solver`` 的 ``_cable.txt`` / ``_stability.txt``：
      * 行数、每行文本骨架（数字替换为 #）必须一致，忽略 ``elapsed_ms``；
      * ``STEP/ITER/CONVERGED`` 等整数字段与表格整数索引精确相等；
      * 浮点字段允许打印精度 1 ULP 与 1e-9 相对容差；
      * ``RES`` / ``RESFIRST`` / ``RESLAST`` 残差允许 0.1 N 绝对容差。

    冻结归档自身的 sha256 仍由调用方独立锁定，本函数只比较重跑结果。
    """
    flines = frozen.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    glines = got.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    if len(flines) != len(glines):
        return False, f"行数不一致: frozen={len(flines)} got={len(glines)}"
    worst_rel = 0.0
    for ln, (raw_f, raw_g) in enumerate(zip(flines, glines), 1):
        line_f = _ELAPSED_RE.sub("elapsed_ms=*", raw_f)
        line_g = _ELAPSED_RE.sub("elapsed_ms=*", raw_g)
        mf = list(_NUM_RE.finditer(line_f))
        mg = list(_NUM_RE.finditer(line_g))
        skel_f = _NUM_RE.sub("#", line_f)
        skel_g = _NUM_RE.sub("#", line_g)
        if skel_f != skel_g:
            return False, f"第 {ln} 行结构不一致: {raw_f[:100]!r} vs {raw_g[:100]!r}"
        if len(mf) != len(mg):
            return False, f"第 {ln} 行数值个数不一致"
        is_stab_point = line_f.startswith("I STEP=")
        for idx, (a_m, b_m) in enumerate(zip(mf, mg)):
            ta, tb = a_m.group(0), b_m.group(0)
            va, vb = float(ta), float(tb)
            if va == vb:
                continue
            km = _KEY_RE.search(line_f[:a_m.start()])
            key = km.group(1) if km else None
            if is_stab_point:
                # 与 compare_replay 的逐点口径一致：STEP/ITER/CONVERGED 精确，
                # LAMBDA/CTRL/DS/PIVOT 相对 1e-9，RES 绝对 0.1 N。
                if idx in (0, 4, 7):
                    return False, f"第 {ln} 行稳定性点整数字段不一致: {ta} vs {tb}"
                if idx == 3:
                    tol = 0.1
                else:
                    tol = max(1.0e-12, 1.0e-9 * max(abs(va), abs(vb)))
            elif key in _EXACT_INT_KEYS:
                if _INT_TOKEN_RE.match(ta) and _INT_TOKEN_RE.match(tb):
                    return False, f"第 {ln} 行整数字段 {key} 不一致: {ta} vs {tb}"
                tol = _num_tol(va, vb, ta, tb, key)
            elif key is None and _INT_TOKEN_RE.match(ta) and _INT_TOKEN_RE.match(tb):
                return False, f"第 {ln} 行整数索引/计数不一致: {ta} vs {tb}"
            else:
                tol = _num_tol(va, vb, ta, tb, key)
            d = abs(va - vb)
            if d > tol:
                return False, (f"第 {ln} 行数值超容差: {ta} vs {tb} "
                               f"|d|={d:.3e} > tol={tol:.3e}")
            if max(abs(va), abs(vb)) > 1e-300:
                worst_rel = max(worst_rel, d / max(abs(va), abs(vb)))
    return True, f"{len(flines)} 行数值等价，worst rel={worst_rel:.3e}"
