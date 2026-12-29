"""BridgeStudio 源码契约定位器（FEM-Eigen 跨仓 CTest 共用）。

BridgeStudio 的 B3 分层把实现迁入 ``bridgestudio/<layer>/`` 后，根目录保留
薄 shim 兼容旧导入。跨仓比较器不能直接读根文件文本，否则正数断言会误报、
负数断言还可能“读不到旧符号”而假绿。本模块沿 shim 头部的迁移标记定位真实
实现；未迁移模块仍读取原文件。
"""

from __future__ import annotations

import re
from pathlib import Path

_MIGRATED_RE = re.compile(r"实现已迁至\s+`?([^`（）\s]+)`?")


def implementation_path(bs_root: Path, relpath: str) -> Path:
    """返回 ``relpath`` 的实现文件；根文件是兼容 shim 时跟随目标路径。"""
    path = bs_root / relpath
    if not path.is_file():
        return path
    head = path.read_text(encoding="utf-8", errors="replace")[:600]
    if "兼容 shim" not in head:
        return path
    match = _MIGRATED_RE.search(head)
    if match is None:
        return path
    target = (bs_root / match.group(1)).resolve()
    try:
        target.relative_to(bs_root.resolve())
    except ValueError:
        return path
    return target if target.is_file() else path


def read_bridge_source(bs_root: Path, relpath: str) -> str:
    """读取 BridgeStudio 实现源码，自动穿透 B3 兼容 shim。"""
    return implementation_path(bs_root, relpath).read_text(
        encoding="utf-8", errors="replace")
