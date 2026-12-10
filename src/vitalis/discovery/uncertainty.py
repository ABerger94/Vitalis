"""Parameter-uncertainty propagation over a ``predict`` callable.

Samples parameters from stated distributions — including the ranges A7 calibration records
on a fitted parameter (``CalibrationProvenance.value_low`` / ``value_high``) — and
propagates them to a distribution of each observable. Uncertainty stays a distribution: the
report carries the mean, standard deviation and the 5th / 50th / 95th percentiles and the
min / max, never a single point pretending to be exact.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass

import numpy as np
from pydantic import BaseModel

Predict = Callable[[Mapping[str, float]], Mapping[str, float]]


@dataclass(frozen=True)
class ParameterDistribution:
    """A parameter's uncertainty. ``uniform`` over [low, high], or ``normal`` with mean /
    sd (clipped to [low, high] when both are given)."""

    kind: str  # "uniform" | "normal"
    low: float | None = None
    high: float | None = None
    mean: float | None = None
    sd: float | None = None

    def sample(self, rng: np.random.Generator, n: int) -> np.ndarray:
        if self.kind == "uniform":
            if self.low is None or self.high is None:
                raise ValueError("uniform needs low and high")
            return rng.uniform(self.low, self.high, n)
        if self.kind == "normal":
            if self.mean is None or self.sd is None:
                raise ValueError("normal needs mean and sd")
            draws = rng.normal(self.mean, self.sd, n)
            if self.low is not None or self.high is not None:
                draws = np.clip(draws, self.low, self.high)
            return draws
        raise ValueError(f"unknown distribution kind '{self.kind}'")

    @classmethod
    def from_range(cls, low: float, high: float) -> ParameterDistribution:
        """A uniform distribution over a calibration range (value_low, value_high)."""
        if high < low:
            raise ValueError("high must be >= low")
        return cls(kind="uniform", low=low, high=high)


class ObservableUncertainty(BaseModel):
    observable: str
    mean: float
    sd: float
    p05: float
    p50: float
    p95: float
    minimum: float
    maximum: float

    def range_text(self) -> str:
        return f"{self.p50:g} (90% {self.p05:g}-{self.p95:g})"


class UncertaintyReport(BaseModel):
    observables: list[ObservableUncertainty]
    samples: int
    seed: int
    parameters: list[str]

    def get(self, observable: str) -> ObservableUncertainty:
        for o in self.observables:
            if o.observable == observable:
                return o
        raise KeyError(observable)


def propagate(
    predict: Predict,
    distributions: Mapping[str, ParameterDistribution],
    observables: list[str],
    *,
    samples: int = 500,
    seed: int = 0,
) -> UncertaintyReport:
    """Monte-Carlo propagation. Draws ``samples`` points, evaluates each, and summarizes
    each observable as a distribution (never a bare point)."""
    names = list(distributions)
    if not names:
        raise ValueError("need at least one distribution")
    rng = np.random.default_rng(seed)
    draws = {n: distributions[n].sample(rng, samples) for n in names}
    values: dict[str, list[float]] = {o: [] for o in observables}
    for i in range(samples):
        point = {n: float(draws[n][i]) for n in names}
        pred = predict(point)
        for o in observables:
            values[o].append(float(pred[o]))
    summaries = []
    for o in observables:
        arr = np.asarray(values[o], dtype=float)
        summaries.append(
            ObservableUncertainty(
                observable=o,
                mean=float(np.mean(arr)),
                sd=float(np.std(arr, ddof=1)) if arr.size > 1 else 0.0,
                p05=float(np.percentile(arr, 5)),
                p50=float(np.percentile(arr, 50)),
                p95=float(np.percentile(arr, 95)),
                minimum=float(np.min(arr)),
                maximum=float(np.max(arr)),
            )
        )
    return UncertaintyReport(observables=summaries, samples=samples, seed=seed, parameters=names)


__all__ = [
    "ObservableUncertainty",
    "ParameterDistribution",
    "Predict",
    "UncertaintyReport",
    "propagate",
]
