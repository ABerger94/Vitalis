"""Software provenance captured with every simulation run."""

from __future__ import annotations

import functools
import hashlib
import platform
import sys
from pathlib import Path

import numpy as np
import scipy
from pydantic import BaseModel, ConfigDict

import vitalis


class SoftwareEnvironment(BaseModel):
    model_config = ConfigDict(frozen=True)

    vitalis_version: str
    python_version: str
    numpy_version: str
    scipy_version: str
    platform: str

    @classmethod
    def capture(cls) -> SoftwareEnvironment:
        return cls(
            vitalis_version=vitalis.__version__,
            python_version=sys.version.split()[0],
            numpy_version=np.__version__,
            scipy_version=scipy.__version__,
            platform=f"{platform.system()}-{platform.machine()}",
        )

    def differences(self, other: SoftwareEnvironment) -> list[str]:
        mine, theirs = self.model_dump(), other.model_dump()
        return [f"{k}: {mine[k]} -> {theirs[k]}" for k in mine if mine[k] != theirs[k]]


def numpy_simd_dispatch() -> list[str]:
    """The SIMD instruction-set targets NumPy dispatches to on this CPU (e.g. ``X86_V4``).

    NumPy's vectorized ``exp``/``log``/``power`` kernels differ in the last bit between
    targets, so bit-for-bit reproduction across machines requires the same list. Not part
    of :class:`SoftwareEnvironment` (that would change stored run records); used by the
    cross-machine compatibility checks. Empty if NumPy does not expose the information.
    """
    try:
        from numpy._core._multiarray_umath import (
            __cpu_dispatch__,
            __cpu_features__,
        )
    except ImportError:  # pragma: no cover - private API moved
        return []
    return sorted(k for k in __cpu_dispatch__ if __cpu_features__.get(k))


#: Subpackages whose code cannot change a simulation's result (presentation, analysis of
#: stored results, file-format translation). Everything else in the package can.
_NON_SIMULATION = frozenset({"ui", "app", "discovery", "interop"})


def _hash_files(paths: list[Path], root: Path) -> str:
    h = hashlib.sha256()
    for path in sorted(paths):
        h.update(path.relative_to(root).as_posix().encode())
        h.update(b"\0")
        h.update(path.read_bytes())
        h.update(b"\0")
    return h.hexdigest()


@functools.cache
def simulation_code_fingerprint() -> str:
    """Hash of the source of every module that can affect a simulation's result.

    The VITALIS version alone does not identify the code: an editable (development)
    install changes without a version bump. Run reuse requires this fingerprint to match,
    so results computed by different code are never served as if computed by this code.
    """
    root = Path(vitalis.__file__).resolve().parent
    files = [
        f
        for f in root.rglob("*.py")
        if f.relative_to(root).parts[0] not in _NON_SIMULATION and "__pycache__" not in f.parts
    ]
    return _hash_files(files, root)


@functools.cache
def observable_code_fingerprint() -> str:
    """Hash of the code that evaluates observables on stored results (see
    :func:`simulation_code_fingerprint`); cached observable values are keyed by it."""
    root = Path(vitalis.__file__).resolve().parent
    files = [root / "discovery" / "metrics.py", root / "data" / "results_store.py"]
    return _hash_files(files, root)
