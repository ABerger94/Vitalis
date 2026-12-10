"""Variance-based (Sobol) global sensitivity, over a ``predict`` callable.

Local sensitivity (``sensitivity.py``) varies one parameter at a time around a point.
Global sensitivity varies all parameters together across their ranges and attributes the
variance of each observable to each parameter: a first-order index ``S1`` (the variance
explained by that parameter alone) and a total index ``ST`` (its share including every
interaction). This distinguishes a parameter that only matters in combination from one
that matters on its own.

Estimated by Saltelli sampling: two independent sample matrices A and B of ``n_base``
rows, plus one hybrid matrix per parameter. Model evaluations: ``n_base * (k + 2)`` for
``k`` parameters. The estimator is Jansen's; standard errors are by bootstrap over rows.
Results are estimates — ``n_base`` must be large for tight indices, and each evaluation is
a full simulation, so the cost is real. Pure over ``predict`` so it is tested with cheap
analytic surrogates.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping

import numpy as np
from pydantic import BaseModel, Field

Predict = Callable[[Mapping[str, float]], Mapping[str, float]]


class SobolIndex(BaseModel):
    parameter: str
    observable: str
    first_order: float  # S1
    total: float  # ST
    first_order_se: float
    total_se: float


class SobolReport(BaseModel):
    observables: list[str]
    parameters: list[str]
    n_base: int
    evaluations: int
    seed: int
    entries: list[SobolIndex]
    notes: list[str] = Field(default_factory=list)

    def ranked(self, observable: str) -> list[SobolIndex]:
        rows = [e for e in self.entries if e.observable == observable]
        return sorted(rows, key=lambda e: -e.total)


def _scale(unit: np.ndarray, ranges: list[tuple[float, float]]) -> np.ndarray:
    lo = np.array([r[0] for r in ranges])
    hi = np.array([r[1] for r in ranges])
    return np.asarray(lo + unit * (hi - lo), dtype=float)


def _evaluate_matrix(
    predict: Predict, names: list[str], matrix: np.ndarray, observables: list[str]
) -> np.ndarray:
    out = np.empty((matrix.shape[0], len(observables)), dtype=float)
    for i, row in enumerate(matrix):
        pred = predict(dict(zip(names, (float(x) for x in row), strict=True)))
        out[i] = [float(pred[o]) for o in observables]
    return out


def sobol_indices(
    predict: Predict,
    ranges: Mapping[str, tuple[float, float]],
    observables: list[str],
    *,
    n_base: int = 256,
    seed: int = 0,
    bootstrap: int = 200,
) -> SobolReport:
    """First-order and total Sobol indices for each (parameter, observable).

    ``ranges`` maps each parameter handle to ``(low, high)``; parameters are sampled
    uniformly. ``n_base`` rows per base matrix. Jansen estimators:
    ``S1 = 1 - mean((B - A_B)^2) / (2 var)`` is avoided in favour of the standard
    ``ST = mean((A - A_B)^2) / (2 var)`` and ``S1 = (mean(B * (A_B - A))) / var``.
    """
    names = list(ranges)
    k = len(names)
    if k == 0:
        raise ValueError("need at least one parameter")
    rng = np.random.default_rng(seed)
    range_list = [ranges[n] for n in names]
    a_unit = rng.random((n_base, k))
    b_unit = rng.random((n_base, k))
    A = _scale(a_unit, range_list)
    B = _scale(b_unit, range_list)
    yA = _evaluate_matrix(predict, names, A, observables)
    yB = _evaluate_matrix(predict, names, B, observables)
    # Hybrid matrices: A with column i taken from B.
    yABi = []
    for i in range(k):
        ab = A.copy()
        ab[:, i] = B[:, i]
        yABi.append(_evaluate_matrix(predict, names, ab, observables))

    entries: list[SobolIndex] = []
    for j, obs in enumerate(observables):
        a = yA[:, j]
        b = yB[:, j]
        var = float(np.var(np.concatenate([a, b]), ddof=1))
        for i, name in enumerate(names):
            abi = yABi[i][:, j]
            s1, st = _indices(a, b, abi, var)
            s1_se, st_se = _bootstrap_se(a, b, abi, var, bootstrap, rng)
            entries.append(
                SobolIndex(
                    parameter=name,
                    observable=obs,
                    first_order=s1,
                    total=st,
                    first_order_se=s1_se,
                    total_se=st_se,
                )
            )
    notes = [
        "Saltelli sampling, Jansen estimators; indices are estimates",
        f"a zero-variance observable yields NaN indices ({n_base} base rows)",
    ]
    return SobolReport(
        observables=list(observables),
        parameters=names,
        n_base=n_base,
        evaluations=n_base * (k + 2),
        seed=seed,
        entries=entries,
        notes=notes,
    )


def _indices(a: np.ndarray, b: np.ndarray, abi: np.ndarray, var: float) -> tuple[float, float]:
    if var == 0:
        return float("nan"), float("nan")
    s1 = float(np.mean(b * (abi - a)) / var)
    st = float(np.mean((a - abi) ** 2) / (2 * var))
    return s1, st


def _bootstrap_se(
    a: np.ndarray,
    b: np.ndarray,
    abi: np.ndarray,
    var: float,
    draws: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    if var == 0 or draws <= 1:
        return float("nan"), float("nan")
    n = a.size
    s1s = np.empty(draws)
    sts = np.empty(draws)
    for d in range(draws):
        idx = rng.integers(0, n, n)
        v = float(np.var(np.concatenate([a[idx], b[idx]]), ddof=1))
        s1s[d], sts[d] = _indices(a[idx], b[idx], abi[idx], v)
    return float(np.nanstd(s1s, ddof=1)), float(np.nanstd(sts, ddof=1))


__all__ = ["Predict", "SobolIndex", "SobolReport", "sobol_indices"]
