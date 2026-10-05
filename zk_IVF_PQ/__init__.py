"""Local loader for the Cargo-built V3DB Python extension."""

from __future__ import annotations

import importlib.machinery
import importlib.util
import pathlib
import sys

_ROOT = pathlib.Path(__file__).resolve().parents[1]
_LIB = _ROOT / "v3db" / "target" / "release" / (
    "libzk_IVF_PQ.dylib" if sys.platform == "darwin" else "libzk_IVF_PQ.so"
)
_NAME = __name__ + ".zk_IVF_PQ"

if not _LIB.exists():
    raise ImportError(f"V3DB extension library not found: {_LIB}")

_loader = importlib.machinery.ExtensionFileLoader(_NAME, str(_LIB))
_spec = importlib.util.spec_from_loader(_NAME, _loader)
if _spec is None:
    raise ImportError(f"could not create import spec for {_LIB}")
_module = importlib.util.module_from_spec(_spec)
sys.modules[_NAME] = _module
_loader.exec_module(_module)

zk_IVF_PQ = _module
