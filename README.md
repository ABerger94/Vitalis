# VITALIS

**Multiscale Biological Systems Laboratory**: a local-first platform for constructing,
simulating and investigating biological systems across levels of organization.

VITALIS is a scientific modeling platform first and a visualization platform second.
Every simulation is reproducible, and every conclusion keeps its assumptions and evidence.

- Specification: [`docs/architecture/technical-specification.md`](docs/architecture/technical-specification.md)
- Alopecia research direction: [`docs/research/alopecia/specification.md`](docs/research/alopecia/specification.md);
  campaign plan [`full-buildout-plan.md`](docs/research/alopecia/full-buildout-plan.md),
  progress in [`buildout-log.md`](docs/research/alopecia/buildout-log.md); model cards in
  [`models/`](docs/research/alopecia/models/) (androgenetic alopecia, alopecia areata, scarring alopecias and anagen effluvium: unvalidated research models);
  evidence ingestion and calibration in [`evidence-pipeline.md`](docs/research/alopecia/evidence-pipeline.md)
- Engine sprints: [`docs/development/sprint-08-plan.md`](docs/development/sprint-08-plan.md)
  (previous: [`sprint-07`](docs/development/sprint-07-plan.md),
  [`sprint-06`](docs/development/sprint-06-plan.md),
  [`sprint-05`](docs/development/sprint-05-plan.md),
  [`sprint-04`](docs/development/sprint-04-plan.md),
  [`sprint-03`](docs/development/sprint-03-plan.md),
  [`sprint-02`](docs/development/sprint-02-plan.md),
  [`sprint-01`](docs/development/sprint-01-plan.md))
- Data ownership: [`docs/architecture/data-ownership.md`](docs/architecture/data-ownership.md)

## Status: Sprint 8 (two-parameter sweeps with heat maps and result caching; Sprint 7: operator splitting)

| Spec technology | State |
|---|---|
| Living Systems Graph | entities, typed relationships with formal semantics, traversal, validation, canonical hashing |
| Mechanism Contract System | immutable versioned contracts; mass action (ODE + SSA, vectorized kernel), Michaelis–Menten, Hill-regulated gene expression (activation/repression, ODE + SSA); cellular uptake, passive transport, growth, division and death; named-state transitions with log-normal or constant hazards |
| Hybrid Simulation Engine | lifecycle, ODE (SciPy, dense output), exact stochastic (Gillespie) and agent-based cell-population solvers (exact division/death events by root finding; optional second-order operator splitting for thousands of cells), unit populations (individual units such as hair follicles moving between named states by exact age-dependent hazards, fixed durations or threshold triggers, competing transitions, per-unit history, typed per-unit variables on compartments updated at transitions and bridged to transition timing, shared environment variables, transition rules that compute per-unit values from mechanisms, per-unit log-normal starting spreads), event queue with timed and sustained (`until`) interventions, pause/resume/cancel, bitwise-exact checkpoints |
| Evidence & Provenance | evidence records cited by entities, mechanisms and bridges (editable in Construct) with biological context (species, site, system) and bibliographic verification (PubMed / Europe PMC); per-component parameter sources, evidence assessments and species-transfer annotations; run records with versions, seeds, environment, events and data hashes; model version lineage and diffs |
| Scientific review | three review levels (unreviewed, technically reviewed, biologically reviewed: credentialed human experts only), pinned to component content hashes and voided by edits; a model's level is the minimum over its components; runs record the level they were computed with; speculative components are listed and their influence measured (`vitalis review`, `vitalis review-influence`) |
| Discovery | observables, one- and two-parameter sweeps with heat maps, reuse of identical runs and cached observables, condition comparisons (CI, Welch), normalized local sensitivity (replicates with common random numbers and standard errors for stochastic models) |
| Adaptive Fidelity | manual representation choice (continuous concentration / discrete count / cell population / unit population), always recorded |
| Interoperability | SBML L2/L3 core import (rate laws recognised as mechanisms, exact or refused with reasons; 0 failures over the SBML Test Suite) and SBML L3V2 export, round-trip tested |
| Causal Scale Bridging | declared, unit-checked molecular → cellular bridges (linear, Hill, Hill repression) with assumptions and validation status recorded in every run |

![Discover workspace](docs/images/discover.png)

![Two-parameter sweep heat map in Discover](docs/images/sweep.png)

![Cell-population experiment: population size and per-cell volume distribution](docs/images/cells.png)

## Quick start

```bash
pip install -e ".[dev,ui]"           # drop ",ui" for a headless install
pytest                               # unit, integration, scientific and (offscreen) UI tests
vitalis demo ./demo-project          # molecular and cell-population experiments, reproduced bit-for-bit
vitalis hair-demo ./hair-project     # unit population: scalp follicle cycle and telogen effluvium
vitalis gui ./demo-project           # desktop shell (also: vitalis-gui)

vitalis experiments ./demo-project   # experiments and their missing runs
vitalis run ./demo-project "Catalytic rate doubling" --workers 4
vitalis versions ./demo-project enzyme
vitalis diff ./demo-project enzyme   # latest version vs the one before
vitalis sensitivity ./demo-project "Catalytic rate doubling" -o max:ES -o "time_to(0.5):P"
vitalis sensitivity ./demo-project "Energy metabolism" -o "max:Cells.count" -r 8 \
    -p glycolysis.k -p "ATP -> growth rate.amplitude"   # stochastic: ± standard error (~5 min)
vitalis sweep ./demo-project "Catalytic rate doubling" "k x S" \
    --axis "catalysis.k=1:20:4:log 1/s" --axis "S=10,50,100 uM"
vitalis run ./demo-project "k x S"   # identical runs (here the control) are reused
vitalis sweep-map ./demo-project "k x S" -o "time_to(0.5):P"   # or --csv grid.csv
vitalis import-sbml model.xml ./demo-project   # needs: pip install -e ".[sbml]"
vitalis export-sbml ./demo-project enzyme enzyme.xml
vitalis show ./demo-project <run-id-prefix>
vitalis reproduce ./demo-project <run-id-prefix>
python examples/basic_reaction/run_basic_reaction.py
python scripts/benchmarks/simulation_baseline.py --sizes 10 100 1000 --glucose 0.5 1 2
```

`vitalis run` executes only the runs that are missing. In sequential mode it checkpoints
under `experiments/<id>/checkpoints/` and continues an interrupted run exactly where it
stopped. A run whose inputs are identical to a completed run (same model content, solver,
overrides, seed, mechanism versions, software environment and simulation code) is
recorded as a reuse of it instead of being simulated again; `--no-reuse` turns this off.
`sweep-map` marks grid points whose mean rests on fewer than all planned replicates and
states what each grid needs for interpretation (see the
[Sprint 8 audit](docs/development/sprint-08-plan.md#audit-correctness-review-before-sprint-9)).

## Minimal API example

```python
from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import compile_model
from vitalis.simulation.engine import Simulation
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

model = ModelDefinition("decay")
a = model.graph.add_entity(BiologicalEntity(entity_type="molecule", name="A"))
b = model.graph.add_entity(BiologicalEntity(entity_type="molecule", name="B"))
model.add_binding(
    MechanismBinding(
        label="A->B",
        mechanism_key="vitalis.kinetics.mass_action",
        mechanism_version="1.0.0",
        ports={
            "reactants": [PortBinding(entity_id=a.id)],
            "products": [PortBinding(entity_id=b.id)],
        },
        parameters={"k": Q(0.5, "1/s")},
    )
)
model.set_initial(a.id, Q(10, "uM"))
model.set_initial(b.id, Q(0, "uM"))

compiled = compile_model(model, default_registry(), Representation.CONCENTRATION)
result = Simulation(
    compiled, SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=1), seed=1
).run()
print(result.status, result.final("A"), result.unit_of("A"))
```

Giving `k` the wrong dimensions (for example `1/(M*s)` for this first-order reaction) is
rejected before the model runs, with a dimensional-analysis error.

Timed interventions are part of an experiment condition and are recorded with each run:

```python
from vitalis.simulation.events import Intervention

config = SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=1)
bolus = Intervention(time=Q(5, "s"), target="A", operation="add", value=Q(10, "uM"))
result = Simulation(compiled, config, seed=1, interventions=(bolus,)).run()
print(result.metadata["events"])  # before/after values of every applied event
```

Cell populations use the same model definition with population, cell-type and environment
entities, cellular mechanisms and scale bridges
(see [`vitalis/biology/cellular/examples.py`](src/vitalis/biology/cellular/examples.py)):

```python
from vitalis.biology.cellular.examples import build_resource_limited_population
from vitalis.simulation.factory import compile_for, create_simulation

model = build_resource_limited_population()  # glucose -> ATP -> (bridges) growth, death
compiled = compile_for(
    model,
    default_registry(),
    Representation.CELL_POPULATION,
    parameter_overrides={"glycolysis.k": Q(0.4, "1/h")},
)
config = SolverConfiguration(
    kind=SolverKind.AGENT_BASED, t_end=48, observation_interval=0.5, time_unit="h"
)
result = create_simulation(compiled, config, seed=1).run()
print(result.series("Cells.count").max(), result.metadata["bridges"][0]["mapping"])
lineage = result.agents.lineage  # parent, generation, birth, fate, cause per cell
cells = result.agents.cells_at(12.0)  # per-cell state at t = 12 h
```
