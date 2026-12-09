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
