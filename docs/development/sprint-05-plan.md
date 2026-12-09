# Sprint 5: Scientific validation and numerical reliability

**Branch:** `sprint-5/scientific-validation`  
**Status:** In progress  
**Primary objective:** Make invalid cellular configurations fail during compilation, protect runtime calculations from invalid dynamically bridged parameters, and expand scientific/numerical validation before adding new model formats or performance features.

## Sprint principles

1. Reject invalid model parameters before simulation whenever they are statically knowable.
2. Guard runtime values supplied by scale bridges; static validation cannot guarantee a dynamic mapping stays in its valid domain.
3. Test mathematical properties and known solutions, not only implementation details.
4. Separate stochastic sampling uncertainty, finite-difference bias, and numerical integration error in reports.
5. Preserve reproducibility, checkpoint compatibility, and existing model hashes unless a documented migration is required.

## Workstream 1 — Validation hardening

### Started
- [x] Require strictly positive cell-division volume thresholds.
- [x] Require strictly positive substrate half-saturation constants when a substrate is bound.
- [x] Require strictly positive external half-saturation constants for saturable membrane uptake.
- [x] Add a runtime guard for non-finite or non-positive dynamically bridged division thresholds.
- [x] Add compilation regression tests for zero division thresholds and zero substrate saturation constants.

### Remaining
- [ ] Audit all mechanism parameters for strict versus non-strict positivity requirements.
- [x] Validate bridge outputs against target parameter domains at runtime, with actionable diagnostics.
- [x] Detect non-finite fluxes, derivatives, and solver result arrays at runtime.
- [ ] Add explicit preflight checks for all initial-state values before integration. (Runtime checks currently reject invalid states before rate evaluation.)
- [x] Reject non-finite integration states and non-positive cell/environment volumes before rate evaluation.
- [ ] Validate positive cell volumes and positive environment volumes throughout execution.
- [ ] Ensure invalid configurations fail before execution wherever possible.

## Workstream 2 — Numerical stability

- [ ] Add extreme-concentration and extreme-rate tests.
- [ ] Test near-zero substrate behavior and non-negative state handling.
- [ ] Test extreme Hill coefficients and regulator concentrations.
- [ ] Add stiff-system reference cases.
- [ ] Compare suitable ODE methods (LSODA, BDF, Radau, and explicit methods where appropriate).
- [ ] Measure convergence as tolerances are tightened.
- [ ] Establish and document numerical operating limits and failure behavior.

## Workstream 3 — Scientific reference benchmarks

- [x] Add closed-form Hill activation and repression transient benchmarks with a first-order decaying regulator.
- [x] Add an analytic Michaelis–Menten uptake/depletion trajectory benchmark.
- [x] Add analytic first- and second-order mass-action decay benchmarks.
- [x] Add an analytic passive-transport equilibration benchmark.
- [x] Compare a first-order ODE decay trajectory with the matched stochastic SSA ensemble mean, using binomial standard errors at every observation.
- [x] Add a first-order mass-action SSA ensemble benchmark against the exact binomial survivor mean and variance, including seeded replay checks.
- [x] Add a cross-representation first-order decay check with matched concentration/count initial conditions and explicit reference-volume conversion.
- [ ] Document benchmark equations, assumptions, tolerances, and expected statistical bounds.

## Workstream 4 — Stochastic experimental validation

- [x] Add replicated toxin-response comparisons across intact-response control, induction-off, and knockout conditions (40 independent replicates per arm).
- [x] Report replicate means, sample standard deviations, 95% confidence intervals, and Welch confidence intervals for treatment differences.
- [x] Document why common-random-number pairing is not valid here: condition-dependent division/death histories desynchronize the event streams, so the experiment uses independent seed groups.
- [x] Test sensitivity estimates over multiple finite-difference step sizes.
- [x] Evaluate delta-method standard-error calibration across replicate counts and covariance structures.
- [x] Distinguish sampling uncertainty from finite-difference bias and solver error.

## Workstream 5 — Reproducibility and regression

- [ ] Verify checkpoint/resume equivalence.
- [ ] Verify deterministic replay and result hashes.
- [ ] Test compatibility with saved projects and historical result records.
- [ ] Run the complete test suite, Ruff checks/format checks, and strict mypy.
- [ ] Ensure CI reports and retains the complete verification results.

## Acceptance criteria

Sprint 5 is complete when:
- Invalid static parameter values are rejected during compilation.
- Dynamic bridge values are checked before they can cause undefined or invalid calculations.
- Non-finite numerical states are detected and reported with useful context.
- Scientific reference tests cover core regulation, transport, kinetics, and stochastic population behavior.
- Numerical convergence and solver operating limits are documented.
- Stochastic comparisons report uncertainty rather than relying on a single seed.
- Existing reproducibility and compatibility guarantees remain intact.
- Full tests, lint, formatting, and strict type checks pass.

## Explicitly out of scope

- SBML import/export (Sprint 6).
- Agent-engine performance redesign (Sprint 7).
- Two-parameter sweep UI and caching (Sprint 8).
- Hybrid fidelity switching (Sprint 9).
- Spatial biology.

## Progress log

### Initial implementation
- Added strict-positive validation for cell division volume thresholds.
- Added strict-positive validation for substrate saturation constants when substrate is bound and external uptake saturation constants for membrane uptake.
- Added a runtime guard for invalid dynamically bridged division thresholds.
- Added regression tests for zero division threshold, zero substrate saturation constant, and zero membrane-uptake saturation constant.
- Added runtime checks for finite bridge outputs, non-negative target parameters, and declared lower/upper bounds, with regression coverage for negative, NaN, and infinite bridge results.
- Added runtime checks for non-finite states, reaction fluxes, derivatives, and solver output arrays; negative death-hazard derivatives; and non-positive cell/environment volumes. Final-state validation now includes integrated hazard arrays.

### Scientific reference benchmark
- Added a fixed-volume, well-mixed population benchmark for saturable membrane uptake. The observed external substrate trajectory is checked against the integrated Michaelis–Menten depletion identity, rather than against another numerical solver.

- Added a two-compartment passive-transport reference case with a closed-form exponential relaxation and volume-weighted equilibrium.

- Added first-order and second-order mass-action decay tests against closed-form concentration trajectories.
- Added Hill activation and repression tests against closed-form transient trajectories driven by a first-order decaying regulator (Hill coefficient n=1).
- Added 100-replicate Gillespie validation for first-order molecular decay against its exact binomial survivor distribution, checking ensemble mean, sample variance, and seeded replay.
- Added a matched ODE/SSA first-order decay comparison: the ODE concentration trajectory is checked against an 80-run SSA ensemble mean with time-dependent binomial standard-error bounds.

### Replicated toxin-response experiment
- Replaced the single-seed toxin challenge with 40 independent stochastic replicates for each of the intact-response control, induction-off, and full-knockout conditions.
- Summarized final cell count, toxicity deaths, extracellular toxin, ATP, and detoxification protein with sample means, sample standard deviations, and two-sided 95% Student-t confidence intervals.
- Estimated control-versus-induction-off treatment differences with unequal-variance Welch 95% confidence intervals; the primary checks require the intervals to support improved survival, fewer toxicity deaths, and lower residual toxin with an intact stress response.
- Did not reuse seed values across arms as a paired design. Since each condition changes division/death event histories, identical initial RNG streams do not stay aligned and would not constitute a valid common-random-number coupling.
- Kept ATP as a reported trade-off endpoint rather than a primary efficacy endpoint; the expected resistance-associated ATP reduction is checked separately.


### Sensitivity uncertainty and finite-difference validation
- Added deterministic first-order decay sensitivity checks at relative steps 0.2, 0.1, 0.05, and 0.025. The exact normalized sensitivity is `-k*T`; the central finite-step estimate is `-sinh(k*T*h)/h`. The observed truncation error is required to decrease quadratically as the step is halved, isolating finite-difference bias from stochastic sampling.
- Added stochastic birth-death sensitivity checks at relative steps 0.2, 0.1, and 0.05 using the same 64 replicate seeds for baseline/up/down within each step. Each estimate is assessed against its own delta-method standard error and the exact normalized sensitivity of one.
- Calibration tests compare reported delta-method standard errors with empirical batch-to-batch spread for independent and correlated baseline/derivative noise at 10, 20, and 40 replicates per batch. A stochastic birth-death model separately validates the estimator across 30 independent batches of eight paired replicates.
- The deterministic benchmark isolates finite-difference truncation and ODE numerical error; the stochastic benchmark reports sampling uncertainty separately. These are distinct error sources and are not combined into a single unexplained tolerance.
