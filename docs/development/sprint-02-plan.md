# Sprint 2: Workers, desktop shell, versioning, discovery, events

Status: **complete.** This sprint covers the six backlog items from
[`sprint-01-plan.md` §9](sprint-01-plan.md#9-sprint-2-backlog-proposed). The rules from
Sprint 1 still hold: scientific correctness, reproducibility and model provenance are
mandatory, and every change below keeps saved projects bitwise reproducible.

## 1. Scope delivered

| # | Backlog item | Delivered |
|---|---|---|
| 1 | Simulation workers | `ExperimentWorker` (spawn process plus command and event queues), pause/resume/cancel, checkpoints in `experiments/<id>/checkpoints/`, resumable `Project.execute_runs`, parallel `run_experiment(workers=N)` |
| 2 | PySide6 shell | Six navigation areas, Inspector dock, Construct editor with live validation, Simulate configuration and progress, Discover plots linked to model data (MVP criterion 14) |
| 3 | Model versioning UX | `ModelDefinition.next_version()` with `derived_from` lineage, `diff_models`, `Project.list_model_versions` / `diff_model_versions`, CLI `versions` / `diff` |
| 4 | Discovery basics | Observables, full-factorial sweeps (`make_sweep`), condition comparisons (CI, Welch test), normalized local sensitivity (CLI, UI) |
| 5 | Performance baseline | `scripts/benchmarks/simulation_baseline.py`; measured first, then optimized (vectorized `FluxKernel`) |
| 6 | Event groundwork | `EventQueue`, `ScheduledEvent`, timed `Intervention`s (set/add/multiply) on experiment conditions, conservation bookkeeping across events |

## 2. Files added or changed

```
src/vitalis/
├── simulation/
│   ├── engine.py            RunControl (pause/resume/cancel), integration segments,
│   │                        event application, checkpoints, resume, SEGMENT_OBSERVATIONS
│   ├── events.py            Intervention, InterventionOperation, ScheduledEvent, EventQueue,
│   │                        compile_interventions, apply_event
│   ├── checkpoints.py       Checkpoint (state + observations so far), exact base64 <f8 arrays
│   ├── kernels.py           FluxKernel: vectorized mass action, bitwise equal to per-mechanism
│   ├── compiler.py          CompiledModel.kernel / reference_fluxes / propensities
│   └── solvers/             advance(y, t, times, rng, interrupt) on both solvers
├── application/
│   ├── experiments.py       interventions on conditions, planned_runs(), parallel execution
│   ├── projects.py          record_outcome, missing_runs, execute_runs (resumable),
│   │                        checkpoint_path, model version listing and diffs
│   ├── workers.py           ExperimentWorker, WorkerEvent
│   ├── model_diff.py        Change, ModelDiff, diff_models
│   └── parsing.py           parse_quantity, parse_overrides, parse_intervention
├── discovery/
│   ├── metrics.py           Observable (final, max, min, mean, auc, time_to(f))
│   ├── sweeps.py            sweep_values, make_sweep
│   ├── comparisons.py       compare_conditions, mean_trajectory
│   └── sensitivity.py       local_sensitivity, sensitivity_for_experiment
├── ui/                      PySide6 + pyqtgraph desktop shell (optional `[ui]` extra)
│   ├── app.py, main_window.py, state.py, inspector.py, widgets.py, dialogs.py
│   └── workspaces/          overview, explore, construct, simulate, discover, library
└── app/main.py              CLI: experiments, run, versions, diff, sensitivity, gui
scripts/benchmarks/simulation_baseline.py
scripts/development/ui_screenshots.py
```

## 3. Design decisions

**Checkpoints resume bitwise.** A checkpoint holds the full `SimulationState`, meaning the
SI state, the RNG bit-generator state and the pending events. It also holds the
observations recorded so far, the expected conserved totals and the event log. Arrays are
stored as base64 little-endian float64, so nothing is lost to decimal formatting. A resumed
run equals an uninterrupted run bit for bit, for ODE, for SSA and with interventions; the
tests verify this. `Project.reproduce` also succeeds on runs that were resumed.

**Integration segments.** In the first draft the engine restarted the integrator at every
observation. The analytical benchmarks found that this degrades the accuracy of multistep
methods: LSODA and BDF restart at first order. With 1 ms observations on first-order decay,
the relative error was 1.9e-5 at `rtol = 1e-8`. The engine now integrates in segments of
`SEGMENT_OBSERVATIONS = 1000` observations and reads the observations inside a segment from
the solver's dense output (`t_eval`). The integrator restarts only at segment ends and at
event times. Both depend only on the configuration and the interventions, never on
checkpointing or interruptions, which is what keeps resumption exact. The same case is now
accurate to 5e-7 or better, and `tests/scientific/test_ode_benchmarks.py` guards against
regression. The constant is recorded in every result's metadata.

**Cancellation and pause.** The solvers call an interrupt hook, from the ODE right-hand side
and once per SSA observation, so pause and cancel take effect in the middle of a segment.
Cancelling discards the partial segment and rolls the RNG back to the segment start, which
leaves a consistent state to checkpoint. Cancelled runs are never recorded. Their
checkpoint is kept, and `execute_runs` resumes from it only if the experiment's config hash
and the run's seed both match. Otherwise the stale checkpoint is discarded.

**Events.** Interventions are scheduled in SI time and resolved against compiled state
variables, with their units checked. In the COUNT representation only integer `set`/`add`
are allowed; `multiply` would need stochastic thinning. When an event makes a value
negative, the value is clipped to zero and the clip is recorded in the event log, never
applied silently. The expected totals of conservation laws are updated with each event's
jump, so final-state validation still catches solver drift. An observation that falls on
an event time shows the post-event state.

**Hash stability.** New optional fields are omitted from serialization while empty:
`ExperimentCondition.interventions` and `ModelDefinition.derived_from`. Definitions saved in
Sprint 1 therefore keep their content hashes.

**Compatibility with Sprint 1 runs.** Because integration segments are a deliberate
numerical change, ODE runs recorded by the Sprint 1 engine no longer reproduce bitwise.
In the demo project they differ by at most 6e-7 µM, which is within solver tolerance, and
the Sprint 1 values were the less accurate ones. SSA runs still reproduce exactly. The
reproduction report does not just flag a mismatch: when the recorded and current
integration schemes differ, it says so under `environment_differences`, because every
result records `integration_segment_observations` in its metadata. Re-run such
experiments to get records that are bitwise reproducible again.

**Workers.** They use the `spawn` start method, which is safe alongside Qt and threads. The
worker opens the project itself and records every run as it finishes. The parent receives
JSON-like events: `started`, `run_started`, `progress`, `checkpoint`, `run_finished`,
`run_cancelled`, `paused`, `resumed`, `error` and `finished`. Parallel execution with
`workers > 1` gives results identical to sequential execution, because each run is fully
determined by its recorded seed and configuration.

**Sensitivity.** Sensitivity uses central differences on each mechanism parameter around
the control condition, with common random numbers (the same seed for every perturbation).
It reports the normalized sensitivity `d ln Y / d ln p` and the absolute `dY/dp`. For
first-order decay, the normalized sensitivity of `A(T)` with respect to `k` equals `-kT`
exactly, and the scientific test reproduces this to 1e-5.

## 4. Performance baseline

The rule was to measure before optimizing. The benchmark uses random mass-action networks
(`python scripts/benchmarks/simulation_baseline.py --sizes 10 100 1000`) on the CI
container, Python 3.13.

| Reactions | RHS eval, before | RHS eval, after kernel | SSA events/s, before | SSA events/s, after |
|---:|---:|---:|---:|---:|
| 10 | 48 µs | 13 µs | 20 054 | 14 993 |
| 100 | 466 µs | 16 µs | 2 501 | 14 161 |
| 1000 | 4 251 µs | 102 µs | 224 | 10 817 |

Per-mechanism Python calls dominated the run time, at about 4 µs per mechanism. The
vectorized `FluxKernel` multiplies its factors in the same order as `MassActionReaction`,
so its results are bitwise identical (`tests/unit/test_kernels.py`) and reproduction stays
exact across the optimization. Very small networks pay a little NumPy overhead.
Above 200 mechanisms, the stoichiometry product uses a sparse matrix. Numba is not needed
yet. The SSA is still the direct method with an O(M) propensity sum; next-reaction or
tau-leaping methods can be added once a model needs them.

## 5. Desktop shell

Run `vitalis gui [project]` or `vitalis-gui`. It needs `pip install -e ".[ui]"`.

| Area | What it does |
|---|---|
| Overview | Project summary, models, experiments, recent runs |
| Explore | Entities filtered by scale, type and name; relationships; evidence; Inspector |
| Construct | Edits a draft (`next_version()` of the saved model): entities, relationships, reactions through the mechanism ports, editable parameters and initial values, live validation per representation, a diff against the saved version, "Save as vN" |
| Simulate | Experiment form (treatments such as `fast: catalysis.k = 20 1/s` and `bolus: add S 50 uM at 10 s`), runs missing runs in an `ExperimentWorker`, progress bars, log, pause, resume and cancel |
| Discover | Mean ± SD per condition; clicking a curve shows the state variable, its entity, its mechanisms and the run provenance in the Inspector (MVP criterion 14); condition comparison table; sensitivity in a worker process |
| Library | Mechanism contracts, model versions with diffs, experiment lineage, evidence |

The screenshots in `docs/images/` are regenerated with
`QT_QPA_PLATFORM=offscreen python scripts/development/ui_screenshots.py`.

![Discover](../images/discover.png)

## 6. Acceptance

- `pytest` passes 138 tests, run offscreen and including UI tests (marked `ui`, skipped
  without PySide6). `ruff check`, `ruff format --check` and `mypy --strict src` are clean.
- Resume is bitwise for ODE, SSA and interventions. A worker that is paused, then cancelled
  and then restarted records every run, and every run reproduces.
- Parallel and sequential runs have equal result hashes.
- Analytical benchmarks pass for observables, sensitivity and dense-grid accuracy.

MVP criteria advanced this sprint (spec §19.3): **14** (plots linked to model data) and
**15** (background execution with progress, pause, cancel and resume). Criteria 7–10
(cells, division and death, populations, scale bridging) remain for Phases 3–5. The event
queue is their prerequisite.

## 7. Sprint 3 backlog (proposed)

1. **Cell entities and discrete-event mechanisms:** division and death as
   `ExecutionType.DISCRETE_EVENT` mechanisms on the event queue, with state-dependent
   triggers. That needs root finding for ODEs (`solve_ivp(events=...)`) and propensity
   triggers for SSA.
2. **Agent populations:** a population container whose number of entity instances
   changes over time, plus serialization of dynamic state in checkpoints.
3. **Solver-state checkpoints:** store the integrator's last step size and order so that
   segments could restart warm. Measure whether this pays off before adopting it.
4. **Sweep UI and result caching:** a sweep builder in Simulate, plus heat maps of
   observables over two axes in Discover.
5. **Evidence editing:** attach literature or data evidence to bindings in Construct,
   with status changes recorded in the audit log.
6. **Packaging:** a signed desktop bundle (PyInstaller or Briefcase), with the spawn
   start method verified in frozen builds.
