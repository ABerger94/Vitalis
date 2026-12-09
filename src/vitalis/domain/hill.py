"""Numerically safe Hill fractions.

The activation fraction is  f(x) = x^n / (K^n + x^n)  and the repression fraction is
1 - f(x) = K^n / (K^n + x^n),  for x >= 0, K > 0, n > 0.

Evaluated literally, x^n overflows for large x or steep curves (inf / inf = NaN), and
K^n can underflow to 0 for small K (0 / 0 = NaN at x = 0). The literal formula is used
wherever it is finite, so results stay bit-for-bit identical to earlier versions and
stored runs keep reproducing. Only non-finite entries are recomputed in the equivalent
logistic form  f = expit(n (ln x - ln K)),  which cannot overflow.
"""

from __future__ import annotations

import numpy as np
from scipy.special import expit


def hill_fraction(x: np.ndarray, K: float, n: float, *, repression: bool = False) -> np.ndarray:
    """Activation (or repression) Hill fraction for non-negative ``x`` (negatives clamp to 0)."""
    x = np.maximum(np.asarray(x, dtype=float), 0.0)
    with np.errstate(over="ignore", under="ignore", invalid="ignore", divide="ignore"):
        xn = x**n
        kn = np.float64(K) ** n  # numpy: inf on overflow (Python floats raise)
        frac = np.asarray(kn / (kn + xn) if repression else xn / (kn + xn), dtype=float)
        bad = ~np.isfinite(frac)
        if np.any(bad):
            z = n * (np.log(x[bad]) - np.log(K))  # x = 0 gives -inf: activation 0
            frac[bad] = expit(-z) if repression else expit(z)
    return frac
