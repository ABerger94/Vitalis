# Scientific reference benchmarks

Every benchmark compares VITALIS against an independent reference: a closed-form
solution, an exact probability distribution, a published result, or a conservation law.
None of them compares VITALIS against itself. Tolerances are those asserted in the tests,
and file names are under `tests/scientific/`.

**How tolerances are chosen**
- **Deterministic benchmarks** use relative tolerances well above the solver's rtol, but
  far below any biologically meaningful difference.
- **Statistical benchmarks** use 4–5 standard-error bounds. That is a false-alarm rate of
  about 1e-4 or 1e-6 per assertion with fixed seeds, so they are not flaky; they fail
  only if the distribution is wrong.
- **Conservation laws** are checked to 1e-9 relative, or 1e-6 for cell-population runs,
  whose events restart the integrator.

## 1. Molecular kinetics (ODE)

| Benchmark | Reference | Tolerance | File |
|---|---|---|---|
| First-order decay A → ∅ | A₀e^(−kt) | rtol 1e-5 (and 1e-6, 1e-7 in later tests); A + B conserved to 1e-9 | `test_ode_benchmarks.py`, `test_population_benchmarks.py` |
| Second-order 2A → ∅ / dimerization | A₀/(1 + 2kA₀t) | rtol 1e-5 to 1e-6; atoms conserved to 1e-9 | both of the above |
| Reversible isomerization | relaxation to B/A = kf/kr | rtol 1e-5; equilibrium ratio 1e-6 | `test_ode_benchmarks.py` |
| Michaelis–Menten | Lambert-W closed form S(t) | rtol 1e-5 | `test_ode_benchmarks.py` |
| Michaelis–Menten to exhaustion | Km·ln(S₀/S) + (S₀ − S) = kcat·E·t | rtol 1e-6; S + P to 1e-9 | `test_numerical_limits.py` |
| Mass action vs. QSSA | quasi-steady-state limit | < 2% of S₀ | `test_ode_benchmarks.py` |
| Dense observation grid | exact decay at 1 ms spacing | < 5e-7 | `test_ode_benchmarks.py` |
| Robertson (stiff) | Hairer & Wanner, t = 40 | 10 × rtol per method; mass to 1e-12 | `test_numerical_limits.py` |
| Stiffness ratio 10¹² | two exponentials | absolute 1e-7 | `test_numerical_limits.py` |
| Tolerance convergence (5 methods) | exponential decay | ≤ 100 × rtol, and ≥ 1000× improvement over rtol 1e-4 → 1e-10 | `test_numerical_limits.py` |

## 2. Gene regulation and transport

| Benchmark | Reference | Tolerance | File |
|---|---|---|---|
| Hill synthesis, constant regulator | P(t) = v/kd·(1 − e^(−kd·t)), v = basal + vmax·f(R) | rtol 1e-6 | `test_regulation_transport.py` |
| Hill, first-order decaying regulator (n = 1) | closed-form transient | rtol 1e-6 | `test_population_benchmarks.py` |
| Steep Hill (n = 60–200; overflow and underflow regimes) | same steady-state solution | rtol 1e-6 | `test_numerical_limits.py` |
| Repressed gene copy number (SSA) | Poisson(v/kd) | mean within 4 SE; Fano factor in [0.8, 1.25] | `test_regulation_transport.py` |
| Passive transport | out − in = e^(−k(1 + V_cells/V_env)t); volume-weighted equilibrium | rtol 1e-6; amount to 1e-9 | `test_regulation_transport.py`, `test_population_benchmarks.py` |
| Membrane uptake (population) | integrated Michaelis–Menten depletion | rtol 1e-6 | `test_population_benchmarks.py` |

## 3. Stochastic simulation (SSA)

| Benchmark | Reference | Tolerance | File |
|---|---|---|---|
| Birth–death stationary distribution | Poisson(k/γ) | mean within 4 SE; Fano factor in [0.8, 1.25] | `test_stochastic_benchmarks.py` |
| Isomerization mean | n₀p(t) exponential | within 4 SE | `test_stochastic_benchmarks.py` |
| First-order decay ensemble | binomial survivor mean and variance | mean within 5 SE; variance within 55% (100 replicates) | `test_population_benchmarks.py` |
| ODE vs. SSA ensemble mean | ODE is the large-copy-number limit | within 5 binomial SE + 1 molecule at every observation | `test_population_benchmarks.py` |
| Dimerization | atom conservation | exact (integers) | `test_stochastic_benchmarks.py` |

## 4. Cell populations

| Benchmark | Reference | Tolerance | File |
|---|---|---|---|
| Exponential volume growth | V₀e^(μt) | rtol 1e-6 | `test_population_benchmarks.py` |
| Synchronous division | division exactly at V = threshold; counts double | atol 1e-6 | `test_population_benchmarks.py` |
| Constant-hazard survival | P(alive) = e^(−ht) (2000 cells); mean death time | 4σ binomial | `test_population_benchmarks.py` |
| Competing death causes | P(cause a) = h_a/(h_a + h_b) | 4σ binomial | `test_population_benchmarks.py` |
| Division partition noise | volume conserved at division | max volume ≤ threshold + 1e-6 | `test_population_benchmarks.py` |
| Uptake + growth | medium + intracellular + incorporated substrate | rtol 1e-6 | `test_population_benchmarks.py` |
| Operator splitting: no shared medium | exact growth and division times at any coupling step | rtol 1e-6; atol 1e-6 | `test_operator_splitting.py` |
| Operator splitting: coupling error | coupled engine (deterministic model) | error ratio 3–5.5 per halving (second order) | `test_operator_splitting.py` |
| Operator splitting: exchange | medium + intracellular + incorporated substrate | rtol 1e-6 at coupling steps of 1 h and 0.1 h | `test_operator_splitting.py` |
| Operator splitting: survival and competing causes | e^(−ht); h_a/(h_a + h_b) | 4σ binomial | `test_operator_splitting.py` |
| Toxin response (40 replicates per arm) | Welch 95% CIs exclude zero in the expected direction | statistical | `test_population_benchmarks.py` |

## 5. Discovery statistics

| Benchmark | Reference | Tolerance | File |
|---|---|---|---|
| Birth–death sensitivity | d ln⟨n⟩/d ln k = 1, d ln⟨n⟩/d ln γ = −1 | within 4 SE + 0.02 | `test_stochastic_benchmarks.py`, `test_sensitivity_uncertainty.py` |
| Finite-difference bias | −sinh(kTh)/h vs. −kT: O(h²) | error ratio 4 ± 3% per step halving | `test_sensitivity_uncertainty.py` |
| Delta-method SE calibration | empirical spread over independent batches | within 10% (synthetic); 0.6–1.6× (SSA, 30 batches) | `test_sensitivity_uncertainty.py` |

## Assumptions shared by all benchmarks

- **Well-mixed compartments:** no spatial gradients.
- **Fixed environment volume.**
- **Cells:** cells within a population are independent apart from the shared medium.
- **Reproducibility:** the stochastic benchmarks use fixed seeds, so they are reproducible
  bit for bit on one platform.
