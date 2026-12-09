"""Observables: scalar summaries of a trajectory used by comparisons and sensitivity."""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np

from vitalis.simulation.results import SimulationResult

_SPEC = re.compile(r"^(final|max|min|mean|auc|time_to)(?:\(([^()]*)\))?:(.+)$")


@dataclass(frozen=True)
class Observable:
    """``kind:variable``. Kinds: final, max, min, mean (time-weighted), auc (trapezoid),
    time_to(fraction) - first time the variable reaches ``fraction`` of its final change.

    Examples: ``final:P``, ``auc:ES``, ``time_to(0.5):P``.
    """

    kind: str
    variable: str
    fraction: float | None = None

    @classmethod
    def parse(cls, spec: str) -> Observable:
        m = _SPEC.match(spec.strip())
        if not m:
            raise ValueError(
                f"invalid observable '{spec}'; use e.g. final:P, auc:S, time_to(0.5):P"
            )
        kind, arg, var = m.group(1), (m.group(2) or "").strip(), m.group(3).strip()
        if kind == "time_to":
            fraction = float(arg) if arg else 0.5
            if not 0 < fraction <= 1:
                raise ValueError("time_to fraction must be in (0, 1]")
            return cls(kind, var, fraction)
        if arg:
            raise ValueError(f"observable '{kind}' takes no argument")
        return cls(kind, var)

    def __str__(self) -> str:
        if self.kind == "time_to":
            return f"time_to({self.fraction:g}):{self.variable}"
        return f"{self.kind}:{self.variable}"

    def unit(self, result: SimulationResult) -> str:
        u = result.unit_of(self.variable)
        if self.kind == "auc":
            return f"{u}*{result.time_unit}"
        if self.kind == "time_to":
            return result.time_unit
        return u

    def evaluate(self, result: SimulationResult) -> float:
        y = result.series(self.variable)
        t = result.times
        if y.size == 0:
            return float("nan")
        if self.kind == "final":
            return float(y[-1])
        if self.kind == "max":
            return float(y.max())
        if self.kind == "min":
            return float(y.min())
        if self.kind in ("mean", "auc"):
            if y.size == 1:
                return float(y[0]) if self.kind == "mean" else 0.0
            area = float(np.sum((y[1:] + y[:-1]) * np.diff(t)) / 2)
            return area / float(t[-1] - t[0]) if self.kind == "mean" else area
        # time_to: linear interpolation of the first crossing of y0 + f*(y_end - y0)
        assert self.fraction is not None
        target = y[0] + self.fraction * (y[-1] - y[0])
        sign = 1.0 if y[-1] >= y[0] else -1.0
        reached = np.flatnonzero(sign * (y - target) >= 0)
        if reached.size == 0 or y[-1] == y[0]:
            return float("nan")
        k = int(reached[0])
        if k == 0:
            return float(t[0])
        y0, y1, t0, t1 = y[k - 1], y[k], t[k - 1], t[k]
        return float(t0 + (target - y0) * (t1 - t0) / (y1 - y0))
