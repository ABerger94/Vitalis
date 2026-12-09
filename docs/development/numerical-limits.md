# Numerical operating limits

These are the measured limits of the VITALIS solvers and how each fails. Every number here
is pinned by a test in `tests/scientific/test_numerical_limits.py` unless marked
otherwise. Measured on Linux x86-64 with scipy's `solve_ivp`.

## 1. Deterministic ODE runs

### Stiffness

The reference stiff problem is Robertson's chemical kinetics:
- A → B at 0.04 /s;
- 2B → B + C at 3·10⁷ /(mM·s);
- B + C → A + C at 10⁴ /(mM·s).

The rate constants span nine orders of magnitude, and the reference solution at t = 40 s
comes from Hairer & Wanner.

| Method | rtol | Worst relative error (A, B, C) | Wall time | A + B + C − 1 |
|---|---|---|---|---|
| LSODA (default) | 1e-6 | 2.3e-7 | <0.01 s | 3e-16 |
| LSODA | 1e-8 | 1.1e-8 | 0.01 s | 2e-15 |
| BDF | 1e-6 | 1.1e-6 | 0.02 s | 0 |
| BDF | 1e-8 | 2.5e-8 | 0.05 s | 7e-16 |
| Radau | 1e-6 | 3.3e-10 | 0.03 s | 4e-16 |
| RK45 (explicit) | 1e-4 | 2.5e-5 | 3.0 s | 1e-14 |

- **Implicit methods** (LSODA, BDF, Radau) reach the published values within 10 × rtol.
  They conserve mass to machine precision and improve as rtol tightens.
- **Explicit methods** stay accurate but need more than 50× as many right-hand-side
  evaluations (here about 100× the wall time). This is why the ODE default is LSODA.
- **Stiffness ratio 10¹²:** first-order decays at 10⁶ /s and 10⁻⁶ /s in one system are
  each reproduced, and the fast species underflows to zero without going negative.

### Tolerance convergence

On exponential decay, all of LSODA, BDF, Radau, RK45 and DOP853 behave as follows:
- The global error stays within 100 × rtol for rtol from 1e-4 to 1e-10.
- The error falls by at least 1000× over that range.

### The absolute-tolerance floor (an operating limit)

The integrator controls the error to roughly `atol + rtol·|y|`. Here `atol` is in **SI
state units**, where mol/m³ equals mM, and its default is 1e-12. A species whose magnitude
is close to `atol` is therefore only resolved to `atol`. The run still **completes**, but
that species is inaccurate:

| Initial value (decay, k = 1/s, t = 5 s) | Relative error at defaults |
|---|---|
| 1 mM to 10⁹ mM | 3.6e-8 |
| 1 nM (1e-6 mM) | 4.3e-5 |
| 1 pM (1e-9 mM) | 2.5e-2 |
| 1 fM and below (≤ 1e-12 mM) | 1.6e-1 |

**Guard (Sprint 5):** a deterministic run whose non-zero initial value lies within
10⁴ × atol emits the warning `solver.atol_resolution`. The warning names the species and
suggests an atol. Following the advice (for example atol = 1e-18 for a 1 fM species)
restores 1e-4 accuracy.

A species that only becomes small during the run, through decay or depletion, cannot be
flagged in advance. If small values matter, lower atol or work in smaller units. The
default tolerances are unchanged, so stored runs keep reproducing.

### Substrate exhaustion

A Michaelis–Menten reaction can be driven to complete depletion, with Km either 1 mM or
1e-6 mM. In both cases it follows the integrated rate law Km·ln(S₀/S) + (S₀ − S) = kcat·E·t
to 1e-6, and conserves S + P to 1e-9. After exhaustion, round-off can leave S at about
−1e-34 mM, far below atol. Rate laws clamp negative inputs to zero, so the undershoot
cannot grow, and result validation accepts it. A zero initial substrate gives an exactly
zero flux, not 0/0. Km = 0 is rejected at compile time.

## 2. Hill functions (regulation mechanisms and bridge mappings)

Evaluated literally, x^n/(K^n + x^n) fails in two ways:
- **Overflow:** with a steep curve or a large regulator, x^n overflows, giving ∞/∞ = NaN.
  An example is n = 200 at 100 × K.
- **Underflow:** with a small K, K^n underflows, giving 0/0 = NaN at x = 0. An example is
  K = 1 nM with n = 60.

The NaN then stopped the run through the runtime finiteness guards. Python-float `K**n`
also raised `OverflowError` outright, for example with K = 10⁶ and n = 200.

`vitalis.domain.hill.hill_fraction` uses the literal formula wherever it is finite.
**Results are therefore bit-for-bit unchanged** for every case that worked before; this is
tested, and the golden project still reproduces. Only non-finite entries are recomputed in
the equivalent logistic form expit(n(ln x − ln K)). The tests check:
- Finiteness, bounds [0, 1], monotonicity and f(K) = ½ for n from 0.5 to 200, K from 1e-9
  to 1e6, and x from 0 to 1e300.
- That steep gene-regulation simulations match their exact solution to 1e-6.

## 3. Stochastic (SSA) runs

- **Cost:** exact Gillespie simulation costs O(number of events), so it scales with copy
  numbers and rates. No approximation is applied.
- **Accuracy:** tested against exact distributions. These are the birth–death stationary
  Poisson distribution and the binomial survivor distribution of first-order decay, both
  in `test_stochastic_benchmarks.py`.
- **Reproducibility:** seeded PCG64 makes runs bit-for-bit reproducible.

## 4. Cell-population (agent-based) runs

- **Integrator:** the default is RK45. Implicit methods stop with a `SolverError` when the
  coupled system has more than `IMPLICIT_STATE_LIMIT` = 3000 state variables, because
  their dense Jacobian would exhaust memory (Sprint 3; not measured again here).
- **Cost, coupled scheme (default):** the run integrates all cells as one coupled system
  and restarts it at every division or death, so the cost grows superlinearly with
  population size.
- **Operator splitting (`coupling_step`, Sprint 7):** each cell integrates independently,
  with its own step size and events, against a medium held at its predicted mid-step
  value. The medium is then updated from the cells' exactly accumulated exchange.
  - Cost grows about linearly with population size; see
    [sprint-07-plan.md](sprint-07-plan.md) for measurements.
  - The coupling error falls as the **square** of the coupling step (measured ratios of
    4.1–4.7 per halving). It is **zero** for cells that do not share a medium.
  - Exchange with the medium conserves mass exactly at any step.
  - A coupling step that would drive the medium negative is halved automatically and
    counted in `solver_statistics.coupling_halvings`.
  - The per-cell integrator is RK45; other `method` values are refused in split mode.
- **Runtime guards:** a run stops with a diagnostic when any of these become non-finite:
  states, fluxes, derivatives or bridge outputs. It also stops on non-positive volumes,
  negative hazard derivatives, or bridge outputs outside their target parameter's domain.

## 5. Compile-time checks added in Sprint 5

**Parameters that must be strictly positive** (zero is rejected), because zero makes the
rate undefined or degenerate:
- Michaelis–Menten `Km`
- Hill `K` and `n`
- membrane-uptake `km`
- growth `ks` when a substrate is bound
- division `volume_threshold`

Every other rate, capacity or hazard may be zero, which is how knockouts are expressed.
All parameters must be non-negative.

**Initial overrides must name an existing state variable.** In cell-population models, an
override such as `Cells` or `Cells:bogus` used to be ignored without error, so an
experiment condition with a typo silently ran the unmodified model. It is now rejected,
and the message lists the valid names, for example `'Cells:count'`.
