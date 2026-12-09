# Sprint 1 — Living Systems Graph + Mechanism Engine (vertical slice)

**Status:** implemented on branch `claude/vitalis-tech-spec-9v0fnm` (90 tests passing,
`ruff` and `mypy --strict` clean).
**Spec phases covered:** Phase 0 (foundation), the core of Phases 1–2, and a deliberately
narrow first cut of Phase 3 (two solvers) and the provenance/reproducibility parts of
Phases 6–7.

## 1. Goal

Prove the scientific foundation end to end, headless, with no UI:

> create and persist biological entities → connect them with typed relationships →
> register executable, versioned mechanisms → validate (structure, semantics, **units**)
> → execute a reaction model → track state over time → display results → save →
> reopen → **reproduce bit-for-bit**.

Reproducibility, provenance, explicit units and benchmark tests ship in this first
sprint, not later.

### In scope

| Capability | Where |
|---|---|
| Units and dimensional analysis | `domain/units.py` |
| Scales, entity types, relationship semantics (all extensible) | `domain/scales.py`, `domain/entities.py`, `domain/relationships.py` |
| Evidence records and statuses | `domain/evidence.py` |
| Living Systems Graph: CRUD, search, traversal, cycles, components, clusters | `graph/registry.py`, `graph/traversal.py` |
| Graph validation (types, direction, scale rules, references, evidence, feedback loops) | `graph/validation.py` |
| Canonical serialization and content hashing | `graph/serialization.py` |
| Mechanism contracts, execution interface, immutable versioned registry | `domain/mechanisms/` |
| Built-in mechanisms: mass action (continuous and stochastic), Michaelis–Menten | `domain/mechanisms/library/` |
| Model definition: graph + mechanism bindings + initial conditions | `domain/model.py` |
| Compiler: binding resolution, rate-law unit checks, stoichiometry, conservation laws | `simulation/compiler.py` |
| Lifecycle state machine, state snapshots, cancellation, progress | `simulation/lifecycle.py`, `simulation/state.py`, `simulation/engine.py` |
| Solvers: ODE (SciPy `solve_ivp`) and exact SSA (Gillespie direct method) | `simulation/solvers/` |
| Final-state validation (finite, non-negative, conservation laws) | `simulation/engine.py` |
| Experiments: control and treatments, replicates, deterministic seeds, branching | `application/experiments.py` |
| Run records with full provenance, and reproduction checks | `application/experiments.py`, `domain/provenance.py` |
| Project storage: JSON documents, SQLite index and audit log, Parquet results, atomic writes | `application/projects.py`, `data/` |
| CLI (`vitalis demo / runs / show / reproduce / validate`) | `app/main.py` |
| Reference models and a runnable example | `biology/molecular/examples.py`, `examples/basic_reaction/` |
| CI (lint, types, tests on Python 3.12 and 3.13) | `.github/workflows/ci.yml` |

### Explicitly out of scope (and why)

| Deferred | Sprint | Reason |
|---|---|---|
| PySide6 desktop shell and graph visualization | 2 | Domain-first: the UI must sit on a model that already works. |
| Worker processes and real pause/resume | 2 | The lifecycle states and cancellation token exist now; process isolation needs the UI's event loop. |
| Agent-based solver, computational cell, division and death | 3–4 | Needs `ExecutionType.DISCRETE_EVENT` / `AGENT_RULE`, already reserved in the contract enum. |
| Scale bridges | 5 | Needs two scales of model to bridge. |
| SBML import, FastAPI, plugins | 6+ | Need the internal model to be stable first. |
| Algebraic-loop detection | 3 | Sprint 1 mechanisms are all rate-based; such loops cannot occur yet (see §5, D6). |

## 2. Dependencies

| Package | Why | Status |
|---|---|---|
| `numpy` | State vectors, RNG (`PCG64`, `SeedSequence`) | runtime |
| `scipy` | `solve_ivp`, `null_space` (conservation laws), `lambertw` (benchmarks) | runtime |
| `pydantic` v2 | Schemas, immutability (`frozen`), validation at boundaries | runtime |
| `networkx` | Cycles, components, communities, centrality | runtime |
| `pyarrow` | Parquet result storage | runtime |
| `pytest`, `ruff`, `mypy` | Tests, lint and format, strict typing | dev |
| `PySide6` | Desktop UI | optional extra `[ui]`, Sprint 2 |
| `pandas` | Analysis convenience | optional extra `[analysis]` |

## 3. Package map (files → classes → responsibility)

```
src/vitalis/
├── app/main.py                         CLI entry point (`vitalis`)
├── domain/
│   ├── identifiers.py                  new_id, stable_id (uuid5), utc_now
│   ├── validation.py                   Severity, ValidationIssue, ValidationReport, ModelValidationError
│   ├── units.py                        Unit, parse_unit, convert, Quantity, Q(...)
│   ├── scales.py                       BiologicalScale, ScaleRegistry
│   ├── entities.py                     EntityType, EntityTypeRegistry, Property, StateVariableSpec, BiologicalEntity
│   ├── relationships.py                RelationshipType, Direction, RelationshipSemantics(+Registry), BiologicalRelationship
│   ├── evidence.py                     EvidenceType, EvidenceStatus, EvidenceRecord
│   ├── representation.py               Representation (manual fidelity selection)
│   ├── provenance.py                   SoftwareEnvironment
│   ├── model.py                        PortBinding, MechanismBinding, InitialCondition, ModelDefinition
│   └── mechanisms/
│       ├── contract.py                 MechanismContract, PortDefinition, ParameterDefinition, ...
│       ├── base.py                     Mechanism (ABC), MechanismSetup, BoundPort, MechanismResult
│       ├── registry.py                 MechanismRegistry, default_registry()
│       └── library/                    MassActionReaction, MichaelisMentenReaction
├── graph/
│   ├── registry.py                     LivingSystemsGraph, GraphError
│   ├── traversal.py                    neighbors, downstream, dependencies, find_cycles, components, clusters
│   ├── validation.py                   validate_graph
│   └── serialization.py                graph_to_dict/from_dict, canonical_json, content_hash
├── simulation/
│   ├── compiler.py                     validate_model, compile_model → CompiledModel
│   ├── lifecycle.py                    SimulationStatus, Lifecycle, ALLOWED_TRANSITIONS
│   ├── state.py                        SimulationState (snapshot / checkpoint payload)
│   ├── engine.py                       Simulation, CancellationToken, validate_final_state
│   ├── results.py                      SimulationResult
│   └── solvers/                        SolverConfiguration, SimulationSolver, ODESolver, GillespieSolver
├── application/
│   ├── experiments.py                  ExperimentDefinition, ExperimentCondition, RunRecord, run/reproduce
│   └── projects.py                     Project
├── data/
│   ├── atomic.py                       atomic_write_bytes/text
│   ├── database.py                     ProjectDatabase (SQLite, migrations, audit log)
│   └── results_store.py                write_result / read_result (Parquet + integrity hash)
└── biology/molecular/examples.py       build_enzyme_kinetics_model, build_birth_death_model
```

Layering: `domain` ← `graph` ← `simulation` ← `application` ← `app`. `data` depends on
`simulation.results`. Nothing imports upward. (`domain/model.py` imports `graph` lazily
for serialization only.)

## 4. Key interfaces

```python
# Mechanism contract (immutable; hash recorded in every run)
class MechanismContract(BaseModel, frozen=True):
    key: str; version: str                     # "vitalis.kinetics.mass_action", "1.0.0"
    category: MechanismCategory; execution_type: ExecutionType
    supported_representations: tuple[Representation, ...]
    ports: tuple[PortDefinition, ...]          # role: consumed | produced | modifier
    parameters: tuple[ParameterDefinition, ...]
    constraints, operating_conditions, evidence_ids, assumptions, limitations
    implementation: str                        # dotted path, for provenance
    content_hash: str (property); id: UUID (uuid5 of key@version)

# Mechanism execution (mechanisms propose changes; solvers apply them)
class Mechanism(ABC):
    @classmethod
    def validate(cls, setup: MechanismSetup) -> ValidationReport   # incl. rate-law dimensions
    def initialize(self) -> None
    def flux(self, y: np.ndarray) -> float                          # deterministic rate
    def propensity(self, y: np.ndarray) -> float                    # stochastic rate
    def execute(self, y: np.ndarray, dt: float) -> MechanismResult  # explicit step
    def export_state(self) -> dict; def import_state(self, state: dict) -> None

# Solver adapter
class SimulationSolver(Protocol):
    kind: SolverKind
    def validate_model(self, model: CompiledModel) -> ValidationReport
    def initialize(self, model: CompiledModel, configuration: SolverConfiguration) -> None
    def step(self, y, t, t_next, rng) -> np.ndarray     # advance between sync boundaries
    def statistics(self) -> dict

# Compilation and execution
compile_model(model, registry, representation, *, parameter_overrides, initial_overrides) -> CompiledModel
Simulation(compiled, config, seed=None).run(cancel=None, progress=None, start_state=None) -> SimulationResult
run_experiment(definition, model, registry) -> list[RunOutcome]
reproduce_run(record, definition, model, registry, original=None) -> ReproductionReport
```

## 5. Design decisions (and deviations from the spec)

- **D1. Identity, adjacency and state are separate.** `BiologicalEntity` does not store
  `relationship_ids` or `mechanism_ids` (spec §5.4). The graph and the model own
  adjacency, so there is one authoritative copy (spec §13.2). Runtime values live in the
  state vector, keyed `"<entity_id>:<variable>"`.
- **D2. Mechanisms are *bound*, not embedded.** A `MechanismBinding` applies a pinned
  contract `key@version` to specific entity state variables, with parameters given as
  `Quantity`. A relationship's `mechanism_id` points to a binding. Without one, a
  relationship stays descriptive: `inhibits` never becomes a coefficient implicitly.
- **D3. Units are checked by dimensional analysis before execution.** For mass action,
  the compiler checks `dim(k) = dim(C)^(1-order) / time` in continuous models and
  `1/time` in count models. All values are converted to SI internally; results are
  reported in each variable's input unit.
- **D4. Representation is explicit and user-selected** (`continuous_concentration` |
  `discrete_count`): the first step of Adaptive Fidelity. Every run records it, and
  nothing switches representation automatically.
- **D5. Completion requires validation.** A run is `COMPLETED` only if all values are
  finite, non-negative state stays non-negative, and every linear conservation law
  (the left null space of the stoichiometry matrix, derived automatically) holds.
  Otherwise the run is `FAILED`, and its data is still returned for inspection.
- **D6. Cycles.** Regulatory feedback loops are `INFO`, containment cycles are `ERROR`.
  Execution-dependency cycles cannot occur in Sprint 1, because every mechanism is a
  rate on state variables with no algebraic assignments. The check arrives with
  algebraic rules or events.
- **D7. Seeds.** Every run has a recorded seed. An "unseeded" run draws one and records
  it. Replicate seeds come from `SeedSequence(base_seed).spawn(n)` and are shared across
  conditions (common random numbers).
- **D8. Synchronization boundaries.** The engine advances solvers between observation
  times (spec §7.5). That gives cancellation points, progress reporting and exact SSA
  checkpoint/resume (memoryless property). The ODE integrator restarts at each
  boundary. This is deterministic and accurate to the configured tolerances; profile
  before changing it.
- **D9. Immutability is enforced by content hash.** Model content hashes exclude volatile
  timestamps. Saving different content under an existing model version, re-registering a
  mechanism version with a different contract, or changing a saved experiment are all
  refused. Variations go through `ExperimentDefinition.branch()`, which records the
  parent and every changed field.
- **D10. Reproduction is bitwise.** `reproduce_run` verifies the experiment hash, model
  hash and each mechanism contract hash, then re-executes and compares the SHA-256 of the
  observation data. Software-environment differences are reported alongside.

## 6. Data ownership

See [`../architecture/data-ownership.md`](../architecture/data-ownership.md).

## 7. Test plan (all implemented)

| Suite | File | What it proves |
|---|---|---|
| unit | `test_units.py` | Parsing, conversion, dimensional errors, `Quantity` range and uncertainty validation |
| unit | `test_entities.py` | Default scales and state schema, relationship direction semantics, scale ordering and extension |
| unit | `test_graph.py` | CRUD, cascade, referential safety, search, traversal, cycles, components, clusters, round-trip, stable hash |
| unit | `test_graph_validation.py` | Unknown types and scales, type constraints, containment scale rule, feedback loop vs containment cycle, dangling references, evidence, enumerated and ranged properties |
| unit | `test_mechanisms.py` | Contract immutability and hashing, registry version immutability, latest-version resolution |
| unit | `test_compiler.py` | Two conservation laws for the enzyme scheme, rate-law unit errors, port cardinality and type, parameter errors, representation support, overrides, document round-trip |
| unit | `test_simulation_core.py` | Lifecycle rules, observation grid, RNG state round-trip, cancellation and progress, final-state validators |
| unit | `test_experiments.py` | Deterministic replicate seeds, immutability, branching diffs, pinned model hash, condition effects |
| scientific | `test_ode_benchmarks.py` | First-order decay; 2A→B (`A0/(1+2kA0t)`); reversible equilibrium; **Michaelis–Menten vs Lambert-W closed form**; elementary scheme → QSSA (<2%); tolerance and method insensitivity; bitwise determinism |
| scientific | `test_stochastic_benchmarks.py` | Birth–death stationary **Poisson** (mean, Fano≈1); binomial isomerization mean; exact integer conservation; seed determinism; **checkpoint resume = uninterrupted run** |
| integration | `test_project_workflow.py` | Create → save → run → reopen → load → reproduce (ODE and SSA); immutability; branching lineage in DB; tampered result, truncated file and edited model detected; CLI demo, runs, show, reproduce and validate |

Run with `pytest` (all), `pytest -m scientific`, or `pytest -m integration`.

## 8. Acceptance — first-milestone checklist

| Milestone item | Status |
|---|---|
| Create and persist biological entities | ✅ graph + model documents + SQLite index |
| Create typed biological relationships | ✅ 18 built-in types with formal semantics, extensible |
| Register executable mechanisms | ✅ versioned, immutable registry |
| Validate mechanisms and their dependencies | ✅ structure, entity types, cardinality, parameters, **units** |
| Execute a basic reaction model | ✅ ODE + SSA |
| Track state changes over time | ✅ observation series, lifecycle history, snapshots |
| Display the model and simulation results | ✅ CLI (`show`, sparklines); Qt views in Sprint 2 |
| Save and reproduce the experiment | ✅ bitwise reproduction with hash verification |

Spec §19.3 MVP criteria advanced this sprint: 1, 2, 3, 4, 5, 6 (two solver categories),
11, 12, 13. Not yet started: 7–10 (cell, division and death, population, scale bridge),
14 (needs UI), 15 (needs worker processes).

## 9. Sprint 2 backlog (proposed)

1. **Simulation workers:** run `Simulation` in a `multiprocessing` worker with a
   queue-based progress/cancel/pause protocol. Write checkpoints (`SimulationState`) to
   `experiments/<id>/checkpoints/`.
2. **PySide6 shell:** main window with the six navigation areas. *Construct* gets an
   entity/relationship editor backed by `LivingSystemsGraph` and a live validation panel.
   *Simulate* gets configuration and progress views. *Discover* gets time-series plots
   linked to the state variables and bindings behind them (MVP criterion 14).
3. **Model versioning UX:** `ModelDefinition.next_version()`, with diffs between versions.
4. **Discovery basics:** parameter sweeps as generated treatments; local sensitivity
   (finite differences on fluxes).
5. **Performance baseline:** benchmark the RHS evaluation and SSA event rate on 10² and
   10³ reaction networks before deciding on vectorized mass action or Numba.
6. **Event mechanisms groundwork:** `ExecutionType.DISCRETE_EVENT` and scheduler event
   queue (prerequisite for cell division and death in Phase 4).
