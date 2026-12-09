# VITALIS

**Multiscale Biological Systems Laboratory**: a local-first platform for constructing,
simulating and investigating biological systems across levels of organization.

VITALIS is a scientific modeling platform first and a visualization platform second.
Every simulation is reproducible, and every conclusion keeps its assumptions and evidence.

- Specification: [`docs/architecture/technical-specification.md`](docs/architecture/technical-specification.md)
- Current sprint: [`docs/development/sprint-01-plan.md`](docs/development/sprint-01-plan.md)
- Data ownership: [`docs/architecture/data-ownership.md`](docs/architecture/data-ownership.md)

## Status: Sprint 1 (headless core)

| Spec technology | State |
|---|---|
| Living Systems Graph | entities, typed relationships with formal semantics, traversal, validation, canonical hashing |
| Mechanism Contract System | immutable versioned contracts; mass action (ODE + SSA), Michaelis–Menten |
| Hybrid Simulation Engine | lifecycle, ODE (SciPy) and exact stochastic (Gillespie) solvers, snapshots, cancellation |
| Evidence & Provenance | evidence records and statuses, run records with versions, seeds, environment and data hashes |
| Adaptive Fidelity | manual representation choice (continuous concentration / discrete count), always recorded |
| Causal Scale Bridging | planned (Phase 5) |

## Quick start

```bash
pip install -e ".[dev]"
pytest                      # unit, integration and scientific benchmark suites
vitalis demo ./demo-project # build models, run experiments, reproduce a run bit-for-bit
vitalis runs ./demo-project
vitalis show ./demo-project <run-id-prefix>
python examples/basic_reaction/run_basic_reaction.py
```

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
