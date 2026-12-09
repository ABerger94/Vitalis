# Sprint 8: Two-parameter sweeps and result caching

**Branch:** `claude/vitalis-tech-spec-9v0fnm`  
**Status:** Complete  
**Primary objective:** Make sweeping one or two parameters (or initial amounts) cheap
to set up, cheap to re-run and easy to read as a heat map. Do this without adding a
second kind of experiment, and without caches that could serve stale or unverifiable
science.

## Design

### A sweep is an experiment

`make_sweep(base, name, axes)` branches the base experiment into a full-factorial grid.
Every grid point becomes a treatment, laid out in row-major order (the last axis varies
fastest). The base's control stays the control. The axes are recorded on the definition
(`ExperimentDefinition.sweep`, a tuple of `SweepAxis(reference, values, log)`), so analyses
can lay conditions back out on the grid. Because a sweep *is* an experiment, it inherits
immutability, seeds, provenance, checkpoints, parallel execution and bitwise reproduction
unchanged. The `sweep` field is omitted from the serialized definition when it is unset,
so existing experiments keep their content hashes.

The grid is capped at `MAX_GRID_POINTS = 10,000` conditions. Each axis must vary a
different reference.

Axes are written as `REF=START:STOP:NUM[:log] UNIT` or `REF=V1,V2,... UNIT`, for example
`catalysis.k=1:20:4:log 1/s` and `S=10,50,100 uM`. `REF` is `<binding>.<parameter>` for a
parameter, or `<entity>` / `<entity>:<variable>` for an initial amount.

### Run reuse by content key

Each completed run gets a **run key**: the content hash of everything that determines its
result:
- model content hash and representation;
- solver configuration;
- the condition's overrides and interventions (not its name);
- seed;
- each mechanism's key, version and contract hash;
- the software environment: VITALIS, Python, NumPy and SciPy versions, and platform;
- a fingerprint of the source of every module that can affect a result. Everything
  except `ui`, `app`, `discovery` and `interop` is included, because an editable install
  changes code without changing the version number.

Before simulating, `execute_runs` (and `run_experiment`, sequential or parallel) looks for
a completed run with the same key. If it finds one, it records a **new** run record:
- it points at the source's Parquet file, whose data hash is verified on load;
- it carries `reused_from` (always the original simulation, never a reuse of a reuse);
- the audit log notes the reuse.

Nothing is copied. The record's experiment, condition, replicate and model version are
its own, so `reproduce` re-executes it from scratch and checks bitwise equality as for any
run.

Replicate seeds depend only on the base seed and the replicate index (common random
numbers across conditions). Reuse happens when the computation is identical, for example:
- a sweep's control (the base's control, with the same seed);
- a re-run of an experiment branched without changes;
- a sweep repeated with an overlapping grid.

A different solver tolerance, seed, duration, model content, environment or code gives a
different key and is simulated. The key is conservative: an explicit override equal to the
model's own value still counts as different from no override.

Only results the current process can vouch for are indexed:
- runs simulated from the start by the current code in the current environment;
- reuses, which inherit their source's key.

Runs completed from a checkpoint are not indexed, because part of the run may have been
computed by other code. Neither are runs recorded before this scheme (see below).

`vitalis run --no-reuse` and `reuse=False` force simulation.

### Observable cache

`Project.observable_values(experiment, spec)` evaluates an observable on every completed
run and stores the values in `observable_cache(run_id, observable, value)`. The spec is
normalized first, so `" final:P "` and `final:P` share entries. Entries are keyed by a
fingerprint of the evaluating code (`discovery/metrics.py`, `data/results_store.py`) as
well as the immutable run, so a corrected observable never serves old values. The heat
map and `sweep-map` read through this cache.

### Schema v2 and v3

Schema version 2 adds:
- `run_keys(run_id → runs, run_key)`, indexed on `run_key`;
- `observable_cache`.

Version 3 keeps the layout but changes the keys (code fingerprint and environment), so
upgrading from v2 empties both tables. Runs recorded before run keys existed are never
indexed, because the code that computed them cannot be established. They still reproduce
as before.

Opening an older project migrates it in place. Both tables are derived indexes; see [data ownership](../architecture/data-ownership.md).

### Interfaces

- CLI:
  - `vitalis sweep PROJECT BASE NAME --axis SPEC [--axis SPEC]` creates the sweep.
  - `vitalis run` executes it, reporting reused runs.
  - `vitalis sweep-map PROJECT SWEEP -o OBSERVABLE [--csv FILE]` prints the grid as
    mean ± SE, or writes CSV with one row per grid point.
- Discover → **Sweep** tab:
  - Describe one or two axes, then create a sweep from the selected experiment.
  - The heat map shows the mean over replicates, with value ticks on both axes and a
    colour bar.
  - Clicking a cell shows mean ± SE (n), plots that condition against the control and
    opens the inspector on its runs, whose provenance shows `reused from`.
  - Sweeps with more than 12 conditions plot only the control and the selected point
    instead of every trajectory.

## Validation

`tests/integration/test_sweeps.py` covers:
- axis parsing;
- row-major grid layout and serialization;
- the grid size and duplicate-reference guards;
- grid statistics against direct computation (SSA, 4 replicates);
- reuse: same result hash and file, `reused_from` pointing at the original, audit entry,
  and bitwise `reproduce` of a reused run;
- no reuse when solver, seed, duration or model content differ, or with `reuse=False`;
- observable cache hits, with evaluations counted;
- v1 → v2 migration and backfill on a copy of the golden project;
- the CLI.

`tests/ui/test_desktop_shell.py` drives the Sweep tab: create, run, map, select a cell,
inspect, and the plotting limit for large sweeps.

## Measurements

Demo enzyme model, 4 × 3 sweep plus control:
- 13 runs in 0.24 s, with the control reused;
- building the grid: 0.029 s the first time, 0.003 s from the observable cache.

## Audit (correctness review before Sprint 9)

The first implementation was reviewed for scientific and computational correctness, not
just interface behaviour. Each finding has a test that fails without its fix.

| # | Finding | Severity | Fix | Test |
|---|---|---|---|---|
| 1 | The run key named the VITALIS version but not the code. An editable install, edited without a version bump, would reuse results computed by the old code. | High | Code fingerprint and full software environment in the key. Only runs the current process can vouch for are indexed. Old and v2 keys are dropped (schema v3). | `test_changed_simulation_code_is_never_reused`, `test_changed_environment_is_never_reused`, `test_runs_completed_from_a_checkpoint_are_not_indexed`, migration tests |
| 2 | Cached observable values claimed to "never go stale", but a fix to an observable would have kept serving the old values. | High | Cache keyed by a fingerprint of the evaluating code. | `test_changed_observable_code_invalidates_cached_values` |
| 3 | The grid mean silently dropped runs where the observable is undefined (e.g. `time_to` when nothing changes), and ignored failed runs, so a mean over a biased subset looked complete. | High | `n_undefined`, `n_failed` and `n_missing` per point, in the CSV and in `caveats()`. CLI cells are marked `*`; heat-map points are marked with an x. | `test_undefined_failed_and_missing_runs_are_counted` |
| 4 | Invalid grid points (unknown reference, wrong unit, negative rate) were accepted and failed part-way through execution. | Medium | `make_sweep(..., model=, registry=)` compiles every axis value and the grid's corners. The CLI and UI always pass the model. | `test_invalid_sweeps_are_refused_before_running` |
| 5 | Labels rounded to 6 digits, so close values (1.0000001 and 1.0000002) got the same condition name and the sweep was rejected. Repeated values gave the same kind of unclear error. | Medium | Shortest labels that tell the values apart; repeated values are refused with a clear message. Overrides always carry the exact values. CSV coordinates are exact. | `test_close_values_get_distinct_exact_enough_labels`, test above |
| 6 | The grid layout was purely positional. | Low | `grid_conditions` checks that every treatment carries its grid coordinates. | `test_grid_layout_is_checked_against_the_overrides` |
| 7 | The heat map's tick labels used 4 digits, and its colour scale stretched rounding-level differences across the whole map. | Low | Exact-enough tick labels. A grid uniform to 1e-9 relative is drawn uniform. The value range is shown in the status line. | UI test, visual check |

Interpretation notes now shown with every grid (`SweepGrid.caveats()`):
- **`time_to`** is measured against each run's own start and end values. Where a run has
  not settled by the end, the value depends on the run's duration as well as on the
  kinetics.
- **Common random numbers:** replicate *r* uses the same seed at every grid point, so
  points are positively correlated. Each SE describes its own point. Differences between
  points are more precise than the separate SEs suggest, so do not read them as
  independent.
- Grid cells are evenly spaced by index. For log-spaced axes, the tick labels carry the
  values.

Verified unchanged:
- A reused result is bit-for-bit identical to a fresh simulation (`reuse=False`) for the
  ODE, stochastic (SSA) and agent-based solvers, sequentially and with 2 workers.
- A reused run reproduces bit for bit.
- The model content hash covers bridges, initial conditions and lineage.
- Replicate seeds do not depend on the replicate count (`SeedSequence.spawn` is
  prefix-stable), so a sweep's control legitimately matches the base's.

Independent oracle: `test_grid_values_match_an_independent_ode_solution` writes
E + S ⇌ ES → E + P out by hand and solves it with SciPy's Radau (rtol 1e-11). Over a
2 × 3 grid of k_cat and S₀, `final:P` and `max:ES` from the heat-map pipeline agree with
it to a relative 1e-5. This checks the simulation, the override mapping, the grid layout
and the statistics end to end.
