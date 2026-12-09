# VITALIS

**Multiscale Biological Systems Laboratory**: a local-first platform for constructing,
simulating and investigating biological systems across levels of organization.

VITALIS is a scientific modeling platform first and a visualization platform second.
Every simulation is reproducible, and every conclusion keeps its assumptions and evidence.

- Specification: [`docs/architecture/technical-specification.md`](docs/architecture/technical-specification.md)
- Current sprint: [`docs/development/sprint-02-plan.md`](docs/development/sprint-02-plan.md)
  (previous: [`sprint-01-plan.md`](docs/development/sprint-01-plan.md))
- Data ownership: [`docs/architecture/data-ownership.md`](docs/architecture/data-ownership.md)

## Status: Sprint 2 (workers, desktop shell, discovery)

| Spec technology | State |
|---|---|
| Living Systems Graph | entities, typed relationships with formal semantics, traversal, validation, canonical hashing |
| Mechanism Contract System | immutable versioned contracts; mass action (ODE + SSA, vectorized kernel), Michaelis–Menten |
| Hybrid Simulation Engine | lifecycle, ODE (SciPy, dense output) and exact stochastic (Gillespie) solvers, event queue with timed interventions, pause/resume/cancel, bitwise-exact checkpoints |
| Evidence & Provenance | evidence records, run records with versions, seeds, environment, events and data hashes; model version lineage and diffs |
| Discovery | observables, parameter sweeps, condition comparisons (CI, Welch), normalized local sensitivity |
| Adaptive Fidelity | manual representation choice (continuous concentration / discrete count), always recorded |
| Causal Scale Bridging | planned (Phase 5) |

![Discover workspace](docs/images/discover.png)

## Quick start

```bash
pip install -e ".[dev,ui]"           # drop ",ui" for a headless install
pytest                               # unit, integration, scientific and (offscreen) UI tests
vitalis demo ./demo-project          # build models, run experiments, reproduce a run bit-for-bit
vitalis gui ./demo-project           # desktop shell (also: vitalis-gui)

vitalis experiments ./demo-project   # experiments and their missing runs
vitalis run ./demo-project "Catalytic rate doubling" --workers 4
vitalis versions ./demo-project enzyme
vitalis diff ./demo-project enzyme   # latest version vs the one before
vitalis sensitivity ./demo-project "Catalytic rate doubling" -o max:ES -o "time_to(0.5):P"
vitalis show ./demo-project <run-id-prefix>
vitalis reproduce ./demo-project <run-id-prefix>
python examples/basic_reaction/run_basic_reaction.py
python scripts/benchmarks/simulation_baseline.py --sizes 10 100 1000
```

`vitalis run` executes only the runs that are missing. In sequential mode it checkpoints
under `experiments/<id>/checkpoints/` and continues an interrupted run exactly where it
stopped.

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
