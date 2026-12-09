"""Vectorized Dormand-Prince 5(4) integration of many independent small ODE systems.

Used by the operator-split agent engine: between medium updates each cell is an
independent, autonomous ODE system. All cells advance together in numpy-vectorized
rounds, but every cell keeps its own clock, step size, error control and duration, so a
cell that needs small steps does not slow the others, and one cell's division or death
never restarts anyone else's integration.

The method, coefficients, error norm (RMS over a cell's components), step-size control
and dense output are those of SciPy's RK45, applied per cell. Events are located per cell
as the first sign change of a margin function between accepted steps (as SciPy does), then
refined by bisection on the 4th-order dense output to machine precision.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from vitalis.simulation.solvers.base import SolverError

# Dormand-Prince 5(4) (scipy.integrate.RK45)
_C = np.array([0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0])
_A = np.array(
    [
        [0.0, 0.0, 0.0, 0.0, 0.0],
        [0.2, 0.0, 0.0, 0.0, 0.0],
        [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0],
        [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0],
        [19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0],
        [9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0],
    ]
)
_B = np.array([35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0])
_E = np.array(
    [
        -71.0 / 57600.0,
        0.0,
        71.0 / 16695.0,
        -71.0 / 1920.0,
        17253.0 / 339200.0,
        -22.0 / 525.0,
        1.0 / 40.0,
    ]
)
_P = np.array(
    [
        [1.0, -8048581381.0 / 2820520608.0, 8663915743.0 / 2820520608.0,
         -12715105075.0 / 11282082432.0],
        [0.0, 0.0, 0.0, 0.0],
        [0.0, 131558114200.0 / 32700410799.0, -68118460800.0 / 10900136933.0,
         87487479700.0 / 32700410799.0],
        [0.0, -1754552775.0 / 470086768.0, 14199869525.0 / 1410260304.0,
         -10690763975.0 / 1880347072.0],
        [0.0, 127303824393.0 / 49829197408.0, -318862633887.0 / 49829197408.0,
         701980252875.0 / 199316789632.0],
        [0.0, -282668133.0 / 205662961.0, 2019193451.0 / 616988883.0,
         -1453857185.0 / 822651844.0],
        [0.0, 40617522.0 / 29380423.0, -110615467.0 / 29380423.0, 69997945.0 / 29380423.0],
    ]
)  # fmt: skip
_SAFETY, _MIN_FACTOR, _MAX_FACTOR = 0.9, 0.2, 10.0
_BISECTIONS = 60

#: f(Y, rows) -> dY/dt for the cells ``rows`` (indices into the batch), Y of shape (k, d).
RHS = Callable[[np.ndarray, np.ndarray], np.ndarray]
#: margin(Y, rows) -> (k,); an event is due once a cell's margin is <= 0.
Margin = Callable[[np.ndarray, np.ndarray], np.ndarray]


@dataclass
class BatchResult:
    y: np.ndarray  # (n, d): state at the end of the duration, or at the event
    tau: np.ndarray  # (n,): elapsed time reached (== duration unless an event fired)
    event: np.ndarray  # (n,) bool
    rounds: int
    cell_steps: int  # accepted + rejected steps summed over cells
    rhs_cells: int  # derivative evaluations summed over cells


def _rms(x: np.ndarray) -> np.ndarray:
    return np.sqrt(np.mean(x * x, axis=1)) if x.shape[1] else np.zeros(x.shape[0])


def integrate_batch(
    f: RHS,
    margin: Margin,
    y0: np.ndarray,
    duration: np.ndarray,
    *,
    rtol: float,
    atol: float,
    interrupt: Callable[[], None] | None = None,
    max_rounds: int = 1_000_000,
) -> BatchResult:
    """Integrate autonomous systems ``dy_i/dt = f(y_i)`` for ``duration[i]`` each, stopping a
    cell early when its ``margin`` falls to zero or below."""
    n, d = y0.shape
    y = y0.astype(float, copy=True)
    tau = np.zeros(n)
    event = np.zeros(n, dtype=bool)
    stats = {"rhs": 0, "steps": 0}
    if n == 0:
        return BatchResult(y, tau, event, 0, 0, 0)
    duration = np.asarray(duration, dtype=float)

    def F(Y: np.ndarray, rows: np.ndarray) -> np.ndarray:
        stats["rhs"] += rows.size
        out = f(Y, rows)
        if not np.all(np.isfinite(out)):
            raise SolverError("cell derivatives contain non-finite values")
        return out

    rows_all = np.arange(n)
    m0 = margin(y, rows_all)
    event[:] = m0 <= 0.0  # due at the start: handled by the caller at tau = 0
    active = ~event & (duration > 0)
    tau[~active & ~event] = duration[~active & ~event]
    if not active.any():
        return BatchResult(y, tau, event, 0, 0, 0)

    # initial step (scipy.integrate._ivp.common.select_initial_step, per cell)
    idx = np.flatnonzero(active)
    fcur = np.zeros_like(y)
    fcur[idx] = F(y[idx], idx)
    scale = atol + np.abs(y[idx]) * rtol
    d0, d1 = _rms(y[idx] / scale), _rms(fcur[idx] / scale)
    h0 = np.where((d0 < 1e-5) | (d1 < 1e-5), 1e-6, 0.01 * d0 / np.maximum(d1, 1e-300))
    h0 = np.minimum(h0, duration[idx])
    f1 = F(y[idx] + h0[:, None] * fcur[idx], idx)
    d2 = _rms((f1 - fcur[idx]) / scale) / h0
    dmax = np.maximum(d1, d2)
    h1 = np.where(
        dmax <= 1e-15, np.maximum(1e-6, h0 * 1e-3), (0.01 / np.maximum(dmax, 1e-300)) ** 0.2
    )
    h = np.zeros(n)
    h[idx] = np.minimum(np.minimum(100 * h0, h1), duration[idx])
    rejected = np.zeros(n, dtype=bool)

    rounds = 0
    K = np.empty((7, 0, d))
    while active.any():
        rounds += 1
        if rounds > max_rounds:
            raise SolverError(f"cell integration exceeded {max_rounds} rounds")
        if interrupt is not None:
            interrupt()
        idx = np.flatnonzero(active)
        Y, T, D = y[idx], tau[idx], duration[idx]
        remaining = D - T
        last = h[idx] >= remaining
        hh = np.where(last, remaining, h[idx])
        tiny = 10 * np.abs(np.nextafter(T, np.inf) - T)
        if np.any(hh < tiny):
            raise SolverError("cell integration step size became too small")
        K = np.empty((7, idx.size, d))
        K[0] = fcur[idx]
        for s in range(1, 6):
            dy = np.tensordot(_A[s, :s], K[:s], axes=1) * hh[:, None]
            K[s] = F(Y + dy, idx)
        y_new = Y + hh[:, None] * np.tensordot(_B, K[:6], axes=1)
        f_new = F(y_new, idx)
        K[6] = f_new
        err = hh[:, None] * np.tensordot(_E, K, axes=1)
        sc = atol + np.maximum(np.abs(Y), np.abs(y_new)) * rtol
        en = _rms(err / sc)
        stats["steps"] += idx.size
        accept = en < 1.0

        with np.errstate(divide="ignore"):
            grow = np.where(en == 0, _MAX_FACTOR, np.minimum(_MAX_FACTOR, _SAFETY * en**-0.2))
            shrink = np.maximum(_MIN_FACTOR, _SAFETY * en**-0.2)
        grow = np.where(rejected[idx], np.minimum(1.0, grow), grow)
        h[idx] = np.where(accept, hh * grow, hh * shrink)
        rejected[idx] = ~accept

        acc = np.flatnonzero(accept)
        if acc.size == 0:
            continue
        rows = idx[acc]
        m_new = margin(y_new[acc], rows)
        crossed = m_new <= 0.0
        if crossed.any():
            c = acc[crossed]
            crows = idx[c]
            Q = np.einsum("snd,sk->ndk", K[:, c], _P)
            Yc, hc = Y[c], hh[c]
            lo, hi = np.zeros(c.size), np.ones(c.size)

            def interp(x: np.ndarray, Yc: np.ndarray = Yc, hc: np.ndarray = hc,
                       Q: np.ndarray = Q) -> np.ndarray:  # fmt: skip
                p = np.cumprod(np.repeat(x[:, None], 4, axis=1), axis=1)
                return np.asarray(Yc + hc[:, None] * np.einsum("ndk,nk->nd", Q, p))

            for _ in range(_BISECTIONS):
                mid = 0.5 * (lo + hi)
                due = margin(interp(mid), crows) <= 0.0
                hi = np.where(due, mid, hi)
                lo = np.where(due, lo, mid)
            y[crows] = interp(hi)
            tau[crows] = T[c] + hi * hc
            event[crows] = True
            active[crows] = False
        keep = acc[~crossed]
        if keep.size:
            krows = idx[keep]
            y[krows] = y_new[keep]
            fcur[krows] = f_new[keep]
            finished = last[keep]
            tau[krows] = np.where(finished, D[keep], T[keep] + hh[keep])
            active[krows[finished]] = False
    return BatchResult(y, tau, event, rounds, stats["steps"], stats["rhs"])
