"""Software provenance captured with every simulation run."""

from __future__ import annotations

import platform
import sys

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
