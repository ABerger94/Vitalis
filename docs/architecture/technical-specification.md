# VITALIS — Technical Design Specification

- **Version:** 1.0
- **Status:** Proposed architecture
- **Product:** Multiscale Biological Systems Laboratory
- **Architecture:** Local-first, modular, extensible scientific desktop platform

> The governing principle: VITALIS is a **scientific modeling platform first and a
> visualization platform second**. Every visualization must represent an underlying model,
> every simulation must be reproducible, and every biological conclusion must retain its
> assumptions and evidence.

Implementation status of each section is tracked in
[`../development/sprint-01-plan.md`](../development/sprint-01-plan.md).

---

## 1. Executive Summary

### 1.1 Product vision

VITALIS is a computational biology platform for constructing, simulating, experimenting
with, and investigating biological systems across multiple levels of organization. It will
support molecular biology; biochemistry and metabolism; cellular biology; genetics and gene
regulation; developmental biology and morphogenesis; physiology and organismal biology;
evolutionary biology; population genetics; ecology and ecosystem dynamics; artificial life;
and scientific experimentation and computational discovery.

VITALIS connects these disciplines through a common biological representation and hybrid
simulation environment. Rather than treating molecular, cellular, tissue, organismal, and
ecological models as independent applications, VITALIS allows compatible models to be
composed into larger biological systems.

### 1.2 Core product proposition

- **Construct:** build biological systems from entities, mechanisms, relationships,
  parameters, and environmental conditions.
- **Simulate:** execute biological models using appropriate numerical, stochastic, spatial,
  and agent-based simulation methods.
- **Discover:** investigate simulation results, identify emergent behavior, evaluate
  competing hypotheses, and determine which model parameters influence observed outcomes.

### 1.3 Product differentiation

The central technology is a combination of:

1. Living Systems Graph (LSG).
2. Mechanism Contract System (MCS).
3. Hybrid Biological Simulation Engine (HBSE).
4. Causal Scale Bridging (CSB).
5. Adaptive Fidelity Manager (AFM).
6. Evidence and Provenance Engine (EPE).

VITALIS must not claim that connecting different biological scales automatically
establishes causality. Cross-scale effects must be defined by explicit coupling
mechanisms, mathematical assumptions, and validation criteria. The platform's originality
comes from making those mechanisms composable, executable, inspectable, and reproducible.

---

## 2. Product Requirements

### 2.1 Primary objectives

VITALIS must:

1. Represent biological entities and relationships consistently.
2. Support executable biological mechanisms.
3. Combine multiple mathematical simulation approaches.
4. Connect models operating at different biological scales.
5. Support artificial organisms and evolving populations.
6. Allow controlled and repeatable experiments.
7. Provide interactive scientific visualization.
8. Preserve scientific evidence and model provenance.
9. Analyze simulation outcomes.
10. Support future extensions through a plugin architecture.

### 2.2 Non-goals for the initial release

The first release will not attempt to: simulate every molecule in a complete living
organism; reproduce a complete human body at molecular resolution; replace specialized
molecular dynamics software; claim that artificial-life organisms are biologically
equivalent to real organisms; automatically discover experimentally validated biological
laws; replace laboratory experimentation; provide clinical diagnosis or treatment
recommendations; or run unrestricted third-party simulation code.

### 2.3 Target users

Biology students; educators; computational biology enthusiasts; researchers developing
computational hypotheses; artificial-life researchers; scientific software developers; and
users interested in evolutionary and ecological systems. The initial product should be
usable by technically capable users without requiring them to write a simulation engine.

---

## 3. Product Architecture

### 3.1 Architectural style

A **modular monolith**: independently testable modules running within one local
application environment, avoiding premature microservice complexity while preserving the
ability to separate expensive computational components later. Six layers: presentation;
application services; biological domain; simulation and computation; scientific data;
persistence and integration.

### 3.2 High-level architecture

```
VITALIS DESKTOP APPLICATION
├── Presentation Layer
│   ├── Main Workspace · Biological Explorer · Systems Graph · Model Builder
│   ├── Experiment Studio · Simulation Viewer · Discovery Workspace · Data Library
├── Application Services
│   ├── Project Manager · Model Manager · Experiment Manager
│   ├── Simulation Coordinator · Dataset Manager · Plugin Manager
├── Biological Domain Layer
│   ├── Living Systems Graph · Entity Registry · Relationship Registry
│   ├── Mechanism Contracts · Biological State · Evidence Registry · Scale Definitions
├── Computation Layer
│   ├── ODE Solver Adapter · Stochastic Solver Adapter · Agent-Based Engine
│   ├── Spatial Simulation Engine · Hybrid Scheduler · Scale Bridging Engine
│   └── Discovery Engine
├── Scientific Data Layer
│   ├── Biological Dataset Import · Model Validation · Unit and Parameter Validation
│   ├── Provenance Tracking · Scientific Standards Adapters
└── Persistence Layer
    ├── SQLite Metadata Database · Project Files · Parquet Result Storage
    └── Biological Asset Storage · Model Archives
```

### 3.3 Runtime architecture

Qt-based UI; application service layer; local simulation coordinator; simulation worker
processes; local data store; optional local HTTP API. Simulation workers execute
independently of the GUI; long-running experiments must never block the UI thread. The
first release supports local computation only; remote execution comes later through a
stable worker interface.

---

## 4. Technology Stack

| Area | Technology | Purpose |
|---|---|---|
| Language | Python 3.12+ | Application and scientific logic |
| Desktop UI | PySide6 | Native desktop application |
| Visualization | PyVista / VTK | Scientific 3D visualization |
| Graph visualization | Cytoscape.js or Qt graph components | Network visualization |
| Numerical computation | NumPy, SciPy | Scientific calculations |
| Accelerated computation | JAX | Optional accelerated numerical models |
| Data analysis | pandas, Polars | Experimental data analysis |
| Scientific storage | Parquet, Arrow | Simulation result storage |
| Database | SQLite initially | Local metadata and project management |
| API | FastAPI | Local and future remote interfaces |
| Validation | Pydantic | Data and API schemas |
| Testing | pytest | Unit and integration tests |
| Packaging | PyInstaller initially | Desktop distribution |
| Version control | Git | Source and model versioning |

**Scientific libraries** (integrated through adapters, never embedded directly into
biological modules): libSBML, Tellurium, COPASI, COBRApy, SciPy, NetworkX, Biopython,
PyVista.

**Performance strategy.** Initially Python domain logic, NumPy/SciPy numerics,
multiprocessing for isolated workers, vectorized arrays. Later Numba/JAX kernels, Rust for
performance-critical execution, GPU where profiling shows benefit. Do not introduce Rust
or GPU complexity before profiling identifies a real bottleneck.

---

## 5. Core Technology I: Living Systems Graph

### 5.1 Purpose

The canonical representation of a biological system: entities, relationships, mechanisms,
evidence and model dependencies, supporting both descriptive and executable
relationships, as a versioned graph with explicit semantics.

### 5.2 Biological scales

`molecular, subcellular, cellular, tissue, organ, organism, population, ecosystem,
biosphere` — extensible. An entity may participate in multiple contexts, but its primary
representation has a declared scale.

### 5.3 Entity categories

`molecule, gene, rna, protein, metabolite, reaction, pathway, organelle, cell, cell_type,
tissue, organ, organism, population, environment, ecosystem, structure` — custom types via
registered extensions.

### 5.4 Entity schema

Every entity has a stable identifier, type, name, description, scale, properties, state
schema, mechanism/relationship/evidence references, source references, model version and
timestamps. Properties support numeric values, text, enumerated states, structured
objects, units, valid ranges, uncertainty and source references.

**Biological state is separated from biological identity**: a cell remains the same
modeled cell while its energy level, gene expression and signaling state change.

### 5.5 Relationship schema

Source, target, type, direction, properties, optional mechanism, evidence, confidence.
Initial types: contains, expresses, encodes, regulates, activates, inhibits, catalyzes,
binds, transports, interacts with, differentiates into, divides into, inherits from,
competes with, consumes, produces, influences survival of, influences reproduction of.

Relationships have formal semantics. An inhibitory relationship must not automatically be
treated as a negative numerical coefficient without a defined mathematical mechanism.

### 5.6 Graph operations

Create/delete entities; update properties; create/delete relationships; search by type and
scale; traverse; find dependencies; detect cycles; connected components; clusters;
validate consistency; graph-derived properties; export.

### 5.7 Graph validation

Detect missing references, invalid relationship directions, unsupported entity types,
missing required properties, invalid scale combinations, mechanism dependency cycles,
incompatible units and invalid model references. Cycles are not inherently invalid in
biological networks: validation must distinguish legitimate feedback loops from
impossible execution dependencies.

---

## 6. Core Technology II: Mechanism Contract System

### 6.1 Purpose

A mechanism is an executable representation of a biological process (enzyme-catalyzed
reactions, gene expression, binding, transport, division, differentiation, mutation,
reproduction, predation, resource consumption). Mechanisms define how biological state
changes.

### 6.2 Mechanism contract

Every mechanism declares: identifier, name, description, category, inputs, outputs,
parameters, units, constraints, execution method, operating conditions, evidence,
assumptions, uncertainty, version.

### 6.3 Execution interface

`validate(context)`, `initialize(context)`, `execute(context, dt) -> MechanismResult`,
`export_state()`, `import_state(state)`. Mechanisms do not modify arbitrary entities; they
produce state changes through a controlled execution context, so the engine can validate
changes, track history, detect invalid values, record provenance, reproduce execution and
support rollback and comparison.

### 6.4 Categories

Chemical, metabolic, regulatory, transport, cellular, spatial, genetic, evolutionary,
ecological.

### 6.5 Versioning

Mechanisms are immutable once used in a finalized experiment. Updating creates a new
version; old experiments retain the exact version they executed.

---

## 7. Core Technology III: Hybrid Biological Simulation Engine

### 7.1–7.2 Purpose and solver architecture

Execute mechanisms with different computational approaches without rewriting the model.
Common solver interface (`validate_model`, `initialize`, `step`, `run`, `export_results`).
Initial solvers: **ODE** (SciPy; enzyme kinetics, metabolism, population growth,
signaling); **stochastic** (expression bursts, binding, reaction events, mutation);
**agent-based** (cells, organisms, predator–prey, evolving populations); **spatial**
(diffusion, migration, tissue organization — begin with a restricted set of models);
**constraint-based** (later COBRApy adapter).

### 7.3 Scheduler

Select solver; initialize state; coordinate intervals; handle discrete events; resolve
dependencies; exchange state; record observations; detect errors; checkpoints;
deterministic replay where possible.

### 7.4 Lifecycle

`CREATED → VALIDATING → INITIALIZING → RUNNING ⇄ PAUSED → COMPLETED | FAILED | CANCELLED`.
A simulation is never successful merely because its process terminated: completion
requires validation of the final state and output integrity.

### 7.5 Time management

Distinguish simulation time, wall-clock time, solver step, event scheduling time and
observation intervals. No single global time step is forced on every mechanism; begin with
explicit synchronization boundaries and solver-specific stepping; multirate later.

### 7.6 State management

State = simulation id, simulation time, entity states, mechanism states, environment
state, pending events, random state, metadata. Snapshots at configurable intervals enable
restart, inspection, branch comparison, reproduction and debugging.

---

## 8. Core Technology IV: Causal Scale Bridging

Connects models at different scales through explicit, mathematically defined bridges
declaring source/destination models and variables, mapping function, aggregation method,
update interval, units, assumptions, uncertainty and validation status. Example chain:
signaling concentration → cellular response → division/death events → population
abundance → tissue outcome; every stage retains its transformation. This is a model of
coupled processes, not proof the real system follows the same causal chain.

Aggregation (detail → summary) and disaggregation (summary → consistent detail) are not
lossless; every bridge declares what is discarded, approximated or inferred. Bridges are
tested for unit consistency, ranges, conservation, numerical stability, sensitivity to
assumptions, update frequency and agreement with reference observations. Unsupported
bridges are marked experimental.

---

## 9. Core Technology V: Adaptive Fidelity Manager

Chooses the level of computational detail (molecular events → concentrations → cells →
tissue fields → organ variables → population statistics → ecosystem dynamics). A fidelity
policy defines representations, switching conditions, information lost, approximation
error, cost and required accuracy. **The initial release lets users select
representations manually**; automatic switching only after measurable error estimates and
validated conversions exist. A detailed representation is never silently replaced;
every change is recorded in the simulation history.

---

## 10. Core Technology VI: Evidence and Provenance Engine

Distinguishes biological knowledge from model assumptions. Evidence categories:
experimental observation, published research, curated database record, established
mathematical model, user-supplied data, simplified assumption, artificial-life rule,
speculative hypothesis. Evidence records hold type, title, authors, year, source
identifier/URL, supported claims, limitations and import time.

Model provenance records source datasets, mechanism versions, parameter sources, user
modifications, imported model references, validation results, assumptions, software
version and experiment history. Evidence statuses — supported, partially supported,
unvalidated, experimental, artificial, contradicted — describe support, not truth.

---

## 11. Biological Domain Modules

Eight laboratories share the biological model, mechanism contracts and engine:
**Molecular** (reactions, kinetics, SBML import first); **Cellular** (a simplified,
documented computational cell with resources, expression, metabolism, signaling, growth,
division and death); **Genetics** (artificial genomes, traits, mutation, inheritance);
**Development & Morphogenesis** (spatial grid, cell agents, differentiation, signaling,
adhesion, migration); **Evolution** (heritable traits, fitness, mutation, generations,
selection, history); **Organism** (simplified physiological subsystems); **Ecosystem**
(populations, resources, consumption, reproduction, mortality, interactions);
**Discovery** (parameter sweeps, replicates, statistics, time-series comparison,
sensitivity analysis). Automated hypothesis generation produces candidates for human
review, never presented as established facts.

---

## 12. Experiment Framework

An experiment is an immutable record of a model configuration and execution: project,
name, hypothesis, model version, control and treatment configurations, random seeds,
solver configuration, observations, status. Workflow: select model → hypothesis →
baseline → conditions → manipulated variables → configure → replicates → execute →
compare → uncertainty → save findings.

Every experiment preserves model version, mechanism versions, parameters, initial state,
random seed, solver configuration, software version, input dataset versions, output data
and validation results. **Reproducibility is a mandatory architectural property.**
Experiments can be branched; branches preserve their parent and record all changes.

---

## 13. Data Architecture

SQLite for metadata, references, experiment definitions and configuration; Parquet for
results and time series; JSON for portable model definitions; binary asset storage;
compressed archives for export. Project layout: `project.json`, `project.db`, `models/`,
`experiments/<id>/{configuration, metadata, results, checkpoints}`, `datasets/`,
`evidence/`, `assets/`, `exports/`, `logs/`.

The implementation must avoid duplicating authoritative data between JSON and SQLite and
must define which representation is authoritative for each data type (see
[`data-ownership.md`](data-ownership.md)). Projects export as self-contained archives;
large external datasets may be referenced, but missing dependencies are reported clearly.

---

## 14. Application Interface

A scientific workbench: clear navigation, dense but readable information, interactive
visualization, direct model inspection, persistent experiment context, smooth movement
between scales. Navigation: **Overview, Explore, Construct, Simulate, Discover,
Library**. Visualizations (2D graphs, 3D structures, tissue views, time series,
population charts, phylogenies, ecosystem networks, sensitivity plots, timelines) are all
linked to inspectable model data: selecting a visual element reveals the entity, state,
relationships and evidence behind it.

---

## 15. Application API

Versioned local FastAPI service under `/api/v1/` for projects, models, entities,
relationships, mechanisms, experiments, simulations, results, datasets and evidence.
Security: bind to localhost by default; authenticate sensitive operations; scoped tokens;
validate inputs; restrict filesystem access; no arbitrary code execution; audit logging;
explicit shutdown. Remote access is never enabled automatically.

---

## 16. Plugin Architecture

Categories: entity providers, mechanism providers, solver adapters, visualization
extensions, dataset importers/exporters, analysis extensions, database connectors.
Plugins ship a manifest (id, name, version, api_version, plugin_type, entrypoint,
permissions) and declare permissions (read models, register mechanisms/solvers,
import/export datasets, network, project files). Plugins run in isolated worker processes
where practical; untrusted plugin code never executes inside the privileged application
process.

---

## 17. Scientific Standards and External Data

SBML, SED-ML, SBGN, BioPAX, CellML, COMBINE archives, FASTA, GenBank, OBO ontologies.
Sources: NCBI, UniProt, RCSB PDB, Ensembl, GEO, KEGG (subject to licensing). Imports
retain source identifiers, retrieval dates, licensing and original metadata. External data
never silently overwrites user-created model information.

---

## 18. Testing and Scientific Validation

Testing is part of the scientific product. **Unit** (entities, relationships, contracts,
units, constraints, solver interfaces, state transitions, serialization, experiment
configuration); **integration** (graph→mechanism, mechanism→solver, solver→state, bridges,
branching, checkpoint recovery, result storage); **scientific benchmarks** (exponential
and logistic growth, enzyme kinetics, simple reaction systems, stochastic birth–death,
diffusion, Mendelian inheritance, basic selection) compared against analytical solutions,
published benchmarks or trusted implementations; **numerical validation** (stability,
conservation, convergence, error bounds, time-step sensitivity, reproducibility, extreme
parameters); **biological validation** (compare to reference observations, document
context and dataset versions, report mismatches and uncertainty, no extrapolation beyond
the validated range); **performance** (entity counts, mechanism throughput, wall time,
memory, traversal latency, serialization, frame rates). No performance claims before
benchmarking real workloads.

---

## 19. MVP Definition

**Objective:** a multiscale cellular system in which molecular mechanisms influence
cellular behavior and cellular behavior influences population dynamics — molecular layer
(small signaling network, simplified gene regulation, energy pathway), cellular layer
(cell agents with internal state, resources, signaling response, growth, division,
death), population layer (composition, resource competition, environmental stress,
growth/decline) and experimental layer (baseline, modified molecular parameters,
replicates, comparisons, sensitivity analysis).

**Acceptance criteria:**

1. A user can create a project.
2. A user can create biological entities.
3. A user can connect entities through typed relationships.
4. A user can register executable mechanisms.
5. The model validator can detect invalid configurations.
6. The simulation engine can execute at least two solver categories.
7. A computational cell can maintain internal state.
8. Cells can divide and die under defined conditions.
9. A population can respond to resource availability.
10. A molecular parameter can influence a cellular response through an explicit scale bridge.
11. Multiple experimental conditions can be compared.
12. Simulation results can be saved and reopened.
13. An experiment can be reproduced using its recorded configuration and random seed.
14. A user can inspect the model state behind a visualization.
15. The application remains responsive during long-running simulations.

The MVP must include automated tests for its scientific mechanisms and solver behavior.

---

## 20. Development Roadmap (12–18 months)

| Phase | Weeks | Focus | Exit criteria |
|---|---|---|---|
| 0 | 1–2 | Engineering foundation | App launches, tests run, modules independent |
| 1 | 3–8 | Living Systems Graph | Construct and save a valid biological system |
| 2 | 9–12 | Mechanism Contract System | Register and execute simple processes |
| 3 | 13–20 | Hybrid Simulation Engine | Multiple solver types execute compatible mechanisms |
| 4 | 21–28 | First Computational Cell | A cell model simulated, inspected, tested |
| 5 | 29–34 | Causal Scale Bridging | Molecular process influences a cell via an explicit bridge |
| 6 | 35–42 | Population & Experiment Lab | Molecular parameters → cell → population outcomes |
| 7 | 43–52 | Scientific Data & Discovery | Import SBML, run, compare, reproducible records |
| 8 | Months 13–18 | Platform expansion | Genetics, evolution, morphogenesis, ecosystems, plugins |

---

## 21. Repository Structure (target)

`src/vitalis/{app, ui, application, domain, graph, simulation, multiscale, biology,
discovery, data, api, plugins, utilities}`, `tests/{unit, integration, scientific,
performance, fixtures}`, `examples/`, `scripts/`, `docs/`. This is the target
architecture; modules are introduced when their implementation begins.

---

## 22. Engineering Standards

- **Code:** type hints throughout core modules; Pydantic at external boundaries; domain
  logic separated from UI; explicit interfaces; no circular imports; consistent logging;
  automated formatting, linting and CI testing.
- **Science:** explicit units; documented assumptions; immutable experiment
  configurations; versioned mechanisms; reproducible seeds; reference benchmarks;
  explicit uncertainty; evidence provenance; validation reports.
- **Performance:** no heavy work in the UI process; batched DB operations; efficient
  result storage; avoid unnecessary graph recomputation; profile before optimizing;
  worker processes; progress and cancellation.
- **Reliability:** atomic saves; checkpoint recovery; transactions; corruption detection;
  explicit error reporting; safe plugin loading; graceful handling of interruptions.

---

## 23. Key Architectural Decisions

| Decision | Initial choice | Reason |
|---|---|---|
| Application | Desktop-first | Local scientific workflow |
| Architecture | Modular monolith | Lower complexity |
| Core language | Python | Scientific ecosystem |
| UI | PySide6 | Desktop flexibility |
| Metadata database | SQLite | Local-first operation |
| Results | Parquet | Efficient scientific datasets |
| Biological representation | Living Systems Graph | Shared model foundation |
| Mechanisms | Contract-based | Reusable execution |
| Simulation | Hybrid solver architecture | Different biology needs different mathematics |
| Cross-scale modeling | Explicit scale bridges | Avoid unsupported causal assumptions |
| Fidelity | User-controlled initially | Avoid unvalidated automatic approximation |
| API | Local FastAPI service | Future external integrations |
| Plugins | Permission-controlled | Extensibility and safety |

---

## 24. Definition of Product Success

A user creates a model; defines molecular, cellular and population entities; connects
them; registers mechanisms; validates; configures a multiscale simulation; the engine
executes it with appropriate solvers; molecular changes influence cells through defined
bridges; cells influence population dynamics; the user runs controlled variations;
Discovery compares results; the user inspects the mechanisms behind outcomes; and the
user saves and reproduces the experiment. Success means moving from a biological
question to an executable model, to a reproducible experiment, to a transparent analysis.

## 25. Final Technical Direction

The Living Systems Graph establishes what exists. The Mechanism Contract System defines
what processes do. The Hybrid Engine executes them. Causal Scale Bridging connects them
across organization. Adaptive Fidelity manages detail. The Evidence and Provenance Engine
establishes what is supported, assumed or unknown.

The first engineering milestone is not an impressive 3D cell animation; it is a
functioning biological model whose entities, mechanisms, state transitions, mathematical
behavior and experimental results are all represented consistently. Scientific
correctness, reproducibility and model provenance are mandatory **from the first
commit**.
