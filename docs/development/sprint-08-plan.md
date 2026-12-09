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
- the VITALIS version.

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

A different solver tolerance, seed, duration, model content or VITALIS version gives a
different key and is simulated. The key is conservative: an explicit override equal to the
model's own value still counts as different from no override.

`vitalis run --no-reuse` and `reuse=False` force simulation.

### Observable cache

`Project.observable_values(experiment, spec)` evaluates an observable on every completed
run and stores the values in `observable_cache(run_id, observable, value)`. The spec is
normalized first, so `" final:P "` and `final:P` share entries. Runs are immutable, so a
cached value can never go stale. The heat map and `sweep-map` read through this cache.

### Schema v2

The project database moves to schema version 2. It adds:
- `run_keys(run_id → runs, run_key)`, indexed on `run_key`;
- `observable_cache`.

Opening an older project migrates it in place and backfills keys for its completed runs.
For example, a copy of the golden project gets keys for all its runs and then reuses them.
Both tables are derived indexes; see [data ownership](../architecture/data-ownership.md).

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
