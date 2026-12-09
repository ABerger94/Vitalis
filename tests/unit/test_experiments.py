import pytest
from pydantic import ValidationError

from vitalis.application.experiments import (
    ExperimentCondition,
    ExperimentDefinition,
    ExperimentError,
    run_experiment,
)
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

CFG = SolverConfiguration(kind=SolverKind.ODE, t_end=5, observation_interval=1)


def _exp(model, **kw) -> ExperimentDefinition:  # type: ignore[no-untyped-def]
    return ExperimentDefinition.for_model(
        model, name="e", representation=Representation.CONCENTRATION, solver=CFG, base_seed=42, **kw
    )


def test_replicate_seeds_are_deterministic_and_distinct(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    exp = _exp(enzyme_model, replicates=5)
    seeds = exp.replicate_seeds()
    assert seeds == _exp(enzyme_model, replicates=5).replicate_seeds()
    assert len(set(seeds)) == 5
    assert seeds[:3] == _exp(enzyme_model, replicates=3).replicate_seeds()


def test_definitions_are_immutable_and_conditions_unique(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    exp = _exp(enzyme_model)
    with pytest.raises(ValidationError):
        exp.name = "x"  # type: ignore[misc]
    with pytest.raises(ValidationError):
        _exp(enzyme_model, treatments=(ExperimentCondition(name="control"),))


def test_branch_records_parent_and_changes(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    base = _exp(enzyme_model)
    child = base.branch(
        "stressed",
        treatments=(ExperimentCondition(name="low S", initial_overrides={"S": Q(10, "uM")}),),
        replicates=3,
    )
    assert child.parent_experiment_id == base.id and child.id != base.id
    assert any(c.startswith("treatments:") for c in child.changes_from_parent)
    assert any(c.startswith("replicates: 1 -> 3") for c in child.changes_from_parent)
    assert child.config_hash() != base.config_hash()
    with pytest.raises(ValueError):
        base.branch("x", id=base.id)


def test_experiment_refuses_changed_model(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    exp = _exp(enzyme_model)
    enzyme_model.graph.update_entity(
        enzyme_model.graph.entity_by_name("S").id, description="edited"
    )
    with pytest.raises(ExperimentError, match="version bump"):
        run_experiment(exp, enzyme_model, registry)


def test_conditions_change_outcomes(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    exp = _exp(
        enzyme_model,
        treatments=(
            ExperimentCondition(name="fast", parameter_overrides={"catalysis.k": Q(20, "1/s")}),
        ),
    )
    outcomes = run_experiment(exp, enzyme_model, registry)
    by = {o.record.condition: o for o in outcomes}
    assert by["fast"].result.final("P") > by["control"].result.final("P")
    assert by["fast"].record.seed == by["control"].record.seed  # common random numbers
    assert all(o.record.status == "completed" for o in outcomes)
    assert by["control"].record.mechanism_versions[0].key == "vitalis.kinetics.mass_action"
