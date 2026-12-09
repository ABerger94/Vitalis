# Sprint 3: Cells, populations and scale bridges

Sprint 3 adds the first level above molecules. Each computational cell carries its own
molecular state, grows, divides and dies, and competes with other cells for a shared
medium. Molecular state controls cell behaviour only through declared, unit-checked
**scale bridges**.

## 1. Scope delivered

| MVP criterion (spec §19.3) | How it is met | Verified by |
|---|---|---|
| 7: a cell maintains internal state | Each cell has its own volume and intracellular concentrations, integrated with growth dilution (dc/dt = r − μc) | `test_cell_volume_grows_exponentially`, mass-balance test |
| 8: cells divide and die under defined conditions | Division when the cell reaches a volume threshold (with Beta-distributed partition noise). Death by an exact integrated-hazard method | synchronous-division and exponential-survival benchmarks |
| 9: a population responds to resource availability | Cells take up glucose from a finite medium; more glucose supports a larger population | `test_population_responds_to_resource_availability` |
| 10: a molecular parameter influences a cellular response through an explicit bridge | Glycolysis rate → ATP → (bridge) growth rate and death hazard | `test_molecular_parameter_changes_population_outcome_through_bridges` |

The previous sprint's backlog items 1 and 2 are done. Cell events are root-found inside the
integrator rather than queued as discrete-event mechanisms; see §3.3.

## 2. Files added or changed

**Domain**
- `domain/bridges.py` (new):
  - `ScaleBridge`, `BridgeMapping` (linear, Hill, Hill repression), `BridgeAggregation`.
  - Unit analysis (`check_mapping_units`) and vectorised `CompiledMapping`.
- `domain/mechanisms/library/cellular.py` (new): four cellular mechanisms.
  - `vitalis.cellular.uptake`: Michaelis–Menten transport from medium to cell.
  - `vitalis.cellular.growth`: substrate-limited volume growth with a biosynthetic cost.
  - `vitalis.cellular.division`: volume threshold plus partition noise.
  - `vitalis.cellular.death`: hazard rate.
- `domain/mechanisms/contract.py`: `ParameterDefinition.bridgeable`. It is omitted when
  false, so existing contract hashes are unchanged.
- `domain/model.py`: `ModelDefinition.bridges` and `add_bridge` (labels are unique). Saved
  documents contain `bridges` only when there are any.
- `domain/representation.py`: `Representation.CELL_POPULATION`.

**Simulation**
- `simulation/agents/compiler.py` (new): compiles population models and validates them.
  It checks compartments, the initial cell count and volume, bridge targets, sources,
  aggregation and units, port locations, and cross-compartment reactions.
- `simulation/agents/engine.py` (new): the `PopulationSimulation` agent-based engine.
- `simulation/factory.py` (new): `compile_for` and `create_simulation` choose the compiler
  and engine for a representation. `COMPATIBLE_SOLVERS` and `DEFAULT_SOLVER` are defined here.
- `simulation/solvers/base.py`:
  - New `SolverKind.AGENT_BASED`.
  - Optional `max_agents` (omitted when unset).
  - Agent-based runs default to RK45 (§3.4).
- `simulation/results.py`: `AgentData` holds per-cell snapshots and the lineage table, and
  is included in the data hash.
- `simulation/checkpoints.py`: `Checkpoint.extra` holds engine-specific state and is
  omitted when empty.

**Data and application**
- `data/results_store.py`: writes `<run>.cells.parquet` and `<run>.lineage.parquet` next to
  the result. A missing or altered companion file fails the hash check.
- `application/experiments.py`: experiments are executed through the factory, and solver
  kinds that do not fit the representation are rejected.
- `application/model_diff.py`: diffs include bridges.
- `discovery/sensitivity.py`: bridge mapping parameters (`<bridge label>.<param>`) can be
  overridden and analysed like mechanism parameters.
- `biology/cellular/examples.py` (new): `build_resource_limited_population()` and
  scaffolding helpers.
- `app/main.py`: the demo adds an agent-based experiment with three conditions and
  reproduces one of its runs.

**UI**
- Construct:
  - New Bridges tab with a `BridgeDialog`.
  - Default state schemas for populations, cell types and environments.
  - Cellular mechanisms bind the cell's `volume` variable automatically.
  - Population models open with cell-population validation.
- Simulate: the representation follows the model, and the solver follows the representation.
- Discover: a Cells tab shows per-cell distributions at a chosen time, plus a lineage
  summary for each condition.

**Tests:** 34 new tests.
- `tests/scientific/test_population_benchmarks.py`: 10 benchmarks.
- `tests/unit/test_populations.py`: 22 unit tests.
- One integration test and one UI test.

## 3. Design decisions

### 3.1 Model structure

```
Population "Cells" ─contains→ CellType "Cell" (state: volume) ─contains→ Glucose_in, ATP
Environment "Medium" (property: volume) ─contains→ Glucose
```

- The initial cell count is the initial condition `Cells:count` (unit `cells`).
- Every founder cell starts from the cell type's initial values.
- A species belongs to exactly one compartment.
- Molecular reactions (mass action, Michaelis–Menten) run either inside every cell or in
  the medium. They may not cross compartments; only cellular mechanisms move matter
  between the cell and the medium.

### 3.2 Continuous within-cell dynamics

Each cell's intracellular concentrations follow its reactions, minus dilution by growth:
μ = (dV/dt)/V and dc/dt = r(c) − μc. Uptake removes Σ v·V_cell / V_medium from the medium.
Together these conserve substrate exactly. The benchmark checks that medium, intracellular
and incorporated substrate add up to a constant within 1e-6.

### 3.3 Exact cell events by root finding

All living cells and the medium form one ODE system. A single event function, the minimum
over cells of two relative margins, finds the next cell event:

- Division: (V_threshold − V)/V_threshold.
- Death: (E − H)/max(E, 1). Here H = ∫h dt is integrated with the state, and E ~ Exp(1) is
  drawn at birth.

Since P(survive to t) = exp(−H(t)), this samples death times exactly even when the hazard
depends on the cell's changing ATP. There is no time-stepping error from a fixed Δt.

When several deaths compete, the cause is chosen with probability proportional to each
hazard. Cells that become due at the same instant are processed in cell-id order, so
results are deterministic for a given seed.

### 3.4 Integrator choice

The state grows with the number of cells. LSODA, BDF and Radau keep a dense Jacobian whose
size is the square of the state size. At about 1,000 cells LSODA ran out of memory during
development. Agent-based configurations therefore default to **RK45**, recorded in the
saved configuration. Above 3,000 coupled state variables, implicit methods stop with an
explanation rather than exhausting memory.

Explicit methods suit the non-stiff cell models of this sprint. Stiff intracellular
chemistry at scale needs a block-structured Jacobian or operator splitting (§7).

### 3.5 Scale bridges

A bridge maps a source variable to a target parameter. The source is a cell variable
(aggregation `per_individual`) or a medium variable (`shared`). The target must be
declared `bridgeable` in the mechanism's contract: currently mu_max, vmax, the division
threshold and the death hazard.

| Mapping | Formula |
|---|---|
| linear | y = intercept + slope·x |
| hill | y = baseline + amplitude·xⁿ/(Kⁿ+xⁿ) |
| hill_repression | y = baseline + amplitude·Kⁿ/(Kⁿ+xⁿ) |

The compiler checks every bridge's dimensions against its source and target. Every bridge
carries:
- the quasi-steady-state assumption, added automatically;
- its declared assumptions and approximations;
- a validation status.

These are copied into each run's metadata. Unvalidated or experimental bridges raise an
info-level validation issue: conclusions that depend on them are hypotheses.

### 3.6 Reproducibility

- Integration restarts happen only at segment ends (every 1,000 observations),
  interventions and cell events. Checkpoints happen at segment ends, as in the molecular
  engine. A resumed run therefore equals an uninterrupted one bit for bit, including
  lineage and per-cell snapshots (`test_resume_from_checkpoint_is_bitwise`).
- The population, its random state and the observations so far are stored in
  `Checkpoint.extra`.
- Molecular runs and documents without bridges keep their earlier hashes. Every new field
  is omitted when it is empty.

### 3.7 Outputs

The population-level series are:
- `Cells.count` and `Cells.biomass` (total volume);
- cumulative `Cells.divisions` and `Cells.deaths`;
- the mean of each cell variable over living cells;
- the medium concentrations.

A mean is undefined (NaN) once no cells are alive. Per-cell snapshots, one row per living
cell per observation, and the complete lineage are stored with the run. The lineage
records each cell's parent, generation, birth, end, fate and cause.

## 4. Example and demo result

`build_resource_limited_population()` has 20 founder cells in 0.15 nL of 2 mM glucose.
Parameter values are illustrative and the bridges are marked `artificial`. Each demo run
covers 48 h:

| Condition | Peak cells | Peak time |
|---|---|---|
| control | 626 | 13 h |
| glycolysis k ÷ 5 | 900 | 15.5 h |
| 4 mM glucose | 1,182 | 14.5 h |

In the control, cells grow until the medium is exhausted, after which ATP collapses and the
population starves.

The impaired-glycolysis result was not anticipated. Lower ATP slows growth through the
bridge, as expected. But the cells also burn less glucose, so the same medium yields more
biomass: a rate-versus-yield trade-off that emerges from the model. The demo hypothesis
states this, and `test_molecular_parameter_changes_population_outcome_through_bridges`
checks the slower early growth.

## 5. Performance

`python scripts/benchmarks/simulation_baseline.py` measures the reference population over
48 h (container CPU, single thread):

| Glucose | Peak cells | Cell events | Wall time | Events/s |
|---|---|---|---|---|
| 0.5 mM | 186 | 368 | 1.7 s | 217 |
| 1 mM | 346 | 700 | 3.6 s | 197 |
| 2 mM | 632 | 1,282 | 7.3 s | 175 |

Each cell event restarts the integrator on a state of size proportional to the number of
cells, so a run costs roughly O(events × cells). That is fine up to a few thousand cells.
Larger populations need the work in §7.

## 6. Acceptance

- `pytest` passes 172 tests (offscreen, including UI). `ruff check`,
  `ruff format --check` and `mypy --strict src` are clean.
- Analytical and statistical benchmarks pass:
  - exponential volume growth (rtol 1e-6);
  - exact synchronous doubling;
  - exponential survival within 4σ, plus the truncated-exponential mean lifetime;
  - volume conservation under noisy division;
  - substrate mass balance.
- Same seed gives identical hashes and different seeds differ. Checkpoint resume is bitwise.
- `vitalis demo` reproduces both a stochastic and an agent-based run bit for bit.

## 7. Sprint 4 backlog (proposed)

1. **Scaling the agent engine:**
   - event batching, i.e. integrating cells independently between medium updates (operator
     splitting with a declared coupling step);
   - block-diagonal Jacobians for stiff cells;
   - a snapshot stride to bound storage.
2. **Spatial environments:** a gridded medium with diffusion and cell positions, starting
   with tissue-level MVP groundwork.
3. **Hybrid fidelity:** switching between agent-based and population-level (ODE) cell
   representations, with the switch recorded (spec Adaptive Fidelity).
4. **Evidence editing:** attach evidence to bindings and bridges in Construct, so bridges
   can move from `unvalidated` to `literature`/`experimental`.
5. **Sweep UI and result caching**, carried over from the Sprint 2 backlog.
6. **Packaging:** a signed desktop bundle, carried over.
