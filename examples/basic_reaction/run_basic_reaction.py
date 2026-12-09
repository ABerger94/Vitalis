"""Sprint 1 vertical slice, step by step.

Build an enzyme model as a Living Systems Graph, bind executable mechanisms, validate it,
run a controlled experiment, persist everything, then reproduce a run bit-for-bit.

    python examples/basic_reaction/run_basic_reaction.py [project_dir]
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition, summarize
from vitalis.application.projects import Project
from vitalis.biology.molecular.examples import build_enzyme_kinetics_model
from vitalis.domain.mechanisms import default_registry
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.compiler import validate_model
from vitalis.simulation.solvers import SolverConfiguration, SolverKind


def main(project_dir: Path) -> None:
    model = build_enzyme_kinetics_model()

    print("== Living Systems Graph ==")
    for entity in model.graph.entities:
        print(f"  {entity.name:<8} {entity.entity_type:<11} scale={entity.biological_scale}")
    for rel in model.graph.relationships:
        src = model.graph.get_entity(rel.source_entity_id).name
        dst = model.graph.get_entity(rel.target_entity_id).name
        mech = f"  [mechanism {model.bindings[rel.mechanism_id].ref}]" if rel.mechanism_id else ""
        print(f"  {src} --{rel.relationship_type}--> {dst}{mech}")

    print("\n== Validation ==")
    print(validate_model(model, default_registry(), Representation.CONCENTRATION))

    project = Project.create(project_dir, "Basic reaction example")
    project.save_model(model)
    experiment = ExperimentDefinition.for_model(
        model,
        name="Substrate titration",
        hypothesis="Initial product formation rate saturates as [S]0 exceeds Km (~11 uM).",
        representation=Representation.CONCENTRATION,
        solver=SolverConfiguration(kind=SolverKind.ODE, t_end=2, observation_interval=0.1),
        control=ExperimentCondition(name="S0=100uM"),
        treatments=tuple(
            ExperimentCondition(name=f"S0={s}uM", initial_overrides={"S": Q(s, "uM")})
            for s in (2, 5, 11, 30)
        ),
        base_seed=0,
    )
    project.save_experiment(experiment)
    outcomes = project.run_experiment(experiment.id)

    print("\n== Product formed after 2 s ==")
    for condition, stats in summarize(outcomes, "P").items():
        print(f"  {condition:<10} P = {stats['mean']:7.3f} uM")

    report = project.reproduce(outcomes[0].record.id)
    print(f"\nReproduced run {outcomes[0].record.id}: {report.reproduced}")
    print(f"Project saved at {project.root}")
    project.close()


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp()) / "basic_reaction")
