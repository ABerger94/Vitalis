# Sprint 7: Agent-engine scaling (operator splitting)

**Branch:** `claude/vitalis-tech-spec-9v0fnm`  
**Status:** Complete  
**Primary objective:** Make cell-population runs scale to thousands of cells. Cells
integrate independently between declared medium updates. The approximation is measured,
bounded and recorded, never hidden.

## Problem

The agent engine integrated every cell and the medium as one coupled ODE system. It
restarted that whole system at every division or death. With N cells there are O(N) events
per generation, and each restart integrates O(N) states, so the cost grows as O(N²). It
took 98 s to follow a population peaking at about 4,000 cells.

## Design

`SolverConfiguration.coupling_step` (in the run's time unit) opts in. Leaving it unset
keeps the coupled scheme, which is unchanged bit for bit: the golden project still
reproduces exactly, and saved configurations and hashes are unchanged.

Each coupling step from `t` to `t + Δ`:
1. **Predict** the medium at `t + Δ` from the coupled derivative at `t` (clipped at 0).
   Hold it at the mid-step average.
2. **Integrate every cell independently** against that frozen medium
   (`simulation/agents/batch.py`):
   - Dormand–Prince 5(4), vectorized across cells.
   - Each cell has its own clock, step size, error control (RMS over its own components,
     as in SciPy) and duration.
   - Events are located per cell on the 4th-order dense output.
   - Dividing cells hand their daughters the rest of the step. A cell's division or death
     never restarts any other cell's integration.
3. **Account exchange exactly.** Rules write each cell's contribution to the medium into a
   per-cell exchange array (`CellContext.exchange`), which is integrated alongside the
   cell. The medium then receives exactly the summed exchange, together with its own
   reactions, so mass is conserved at any step. A rule that still writes only the
   population total is refused in split mode rather than silently dropped.
4. **Guard positivity.** If the medium would turn negative, the step is retried from the
   same state and random-number state with half the length, and counted in
   `coupling_halvings`.

**Other properties:**
- **Deterministic step boundaries.** Each observation interval is cut into equal steps no
  longer than `coupling_step`, so checkpoint resume is bit for bit.
- **Ordering.** Within a step, events are processed in (time, cell id) order.
- **Accuracy.** Holding the medium at its mid-step value makes the scheme second order in
  Δ. Cells that share no medium are integrated exactly.

## Deliverables

- [x] `simulation/agents/batch.py`: batched per-cell RK45 with per-cell durations and event
  location.
- [x] Split mode in `PopulationSimulation`:
  - prediction, exact exchange, transactional steps and halving;
  - lineage, per-cause death counts, `max_agents` and `max_events` handled as before;
  - statistics `coupling_steps`, `coupling_halvings` and `cell_steps`, reported only in
    split mode.
- [x] `CellContext.exchange` and per-cell exchange in membrane uptake and passive
  transport. The coupled path keeps its exact arithmetic.
- [x] `coupling_step` in the solver configuration (omitted when unset), in the desktop app
  (*Simulate → New experiment → Coupling step*) and in the benchmark script
  (`--coupling 0 0.5`).
- [x] Tests: `tests/scientific/test_operator_splitting.py` (14 tests).
  - The batch integrator against closed forms, including empty and zero-duration batches.
  - Without a medium, splitting is exact at a 5 h step: e^(μt) growth and division times
    to 1e-6.
  - Constant-hazard survival and competing death causes (4σ binomial bounds).
  - Substrate conservation to 1e-6 at coupling steps of 1 h and 0.1 h.
  - **Second-order convergence** against the coupled engine on a deterministic model.
  - Automatic halving when the medium would turn negative.
  - Bitwise reproducibility, bitwise checkpoint resume, and configuration rules.

## Measurements

Platform: Linux x86-64, Python 3.13. The model is the reference resource-limited
population over 48 h, with observations every 0.5 h, scaled by medium glucose. The split
runs use a coupling step of 0.5 h.

| peak cells | cell events | coupled | split (0.5 h) | speed-up |
|---|---|---|---|---|
| ~1,160 | 2,350 | 18.7 s | 2.5 s | 7× |
| ~2,140 | 4,360 | 37.3 s | 3.2 s | 12× |
| ~4,070 | 8,290 | 98.2 s | 4.6 s | 21× |
| ~7,870 | 16,070 | not run | 8.7 s | n/a |

The coupled run at ~7,870 cells was not attempted: extrapolating the coupled scaling
suggests several minutes.

**Coupling error.** This is the maximum relative error in medium glucose and biomass
against the coupled engine. The model is the deterministic uptake model: equal division,
no deaths, rtol 1e-10.

| coupling step (h) | 0.5 | 0.25 | 0.125 | 0.0625 | 0.03125 |
|---|---|---|---|---|---|
| error | 7.0e-3 | 1.5e-3 | 3.1e-4 | 7.3e-5 | 1.8e-5 |
| ratio | n/a | 4.7 | 4.7 | 4.3 | 4.1 |

**Stochastic equivalence.** On the reference population (0.5 mM glucose, 16 seeds each),
coupled and split runs (0.25 h) agree statistically:

| measure | coupled | split | Welch p |
|---|---|---|---|
| peak count | 185.6 ± 0.9 | 185.3 ± 1.3 | 0.87 |
| time of peak (h) | 12.9 ± 0.1 | 12.9 ± 0.1 | 0.62 |
| deaths | 196.8 ± 1.2 | 195.8 ± 1.5 | 0.59 |

## Choosing a coupling step

- Pick a step that is short against the time the medium takes to change appreciably, such
  as the depletion time of a nutrient.
- Check convergence by halving it once: second order means the difference between the two
  runs is about 3/4 of the coarser run's error.
- `coupling_halvings > 0` in a run's solver statistics means the requested step was too
  long somewhere.
- Leave `coupling_step` unset for exact, small-population runs and for reference results.

## Follow-up candidates

- Adaptive coupling step from an embedded error estimate of the medium.
- Sweep UI and result caching (Sprint 8); hybrid fidelity switching (Sprint 9).
