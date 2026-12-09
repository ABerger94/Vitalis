"""End-to-end: build -> save -> experiment -> persist -> reopen -> reproduce."""

from pathlib import Path

import pytest

from vitalis.app.main import main
from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition
from vitalis.application.projects import ImmutableRecordError, Project, ProjectError
from vitalis.biology.molecular.examples import build_birth_death_model
from vitalis.data.results_store import ResultIntegrityError, read_result
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

pytestmark = pytest.mark.integration


def _enzyme_experiment(model) -> ExperimentDefinition:  # type: ignore[no-untyped-def]
    return ExperimentDefinition.for_model(
        model,
        name="kcat sweep",
        representation=Representation.CONCENTRATION,
        solver=SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=0.5),
        treatments=(
            ExperimentCondition(name="fast", parameter_overrides={"catalysis.k": Q(20, "1/s")}),
        ),
        base_seed=1,
    )


def test_full_workflow_survives_reopen_and_reproduces(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    root = tmp_path / "proj"
    with Project.create(root, "test") as project:
        project.save_model(enzyme_model)
        exp = _enzyme_experiment(enzyme_model)
        project.save_experiment(exp)
        outcomes = project.run_experiment(exp.id)
        assert [o.record.condition for o in outcomes] == ["control", "fast"]

    with Project.open(root) as project:
        assert project.name == "test"
        assert project.load_model(enzyme_model.id).content_hash() == enzyme_model.content_hash()
        runs = project.list_runs(exp.id)
        assert len(runs) == 2
        result = project.load_result(runs[0].id)
        assert result.data_hash() == outcomes[0].result.data_hash()
        assert result.variables == outcomes[0].result.variables
        report = project.reproduce(str(runs[1].id)[:8])
        assert report.reproduced and report.max_abs_difference == 0.0
        audit = project.db.query("SELECT action FROM audit_log ORDER BY id")
        assert [a["action"] for a in audit][-1] == "run.reproduced"


def test_stochastic_runs_reproduce_from_seed(tmp_path: Path, registry) -> None:  # type: ignore[no-untyped-def]
    model = build_birth_death_model()
    with Project.create(tmp_path / "p", "ssa") as project:
        project.save_model(model)
        exp = ExperimentDefinition.for_model(
            model,
            name="noise",
            representation=Representation.COUNT,
            solver=SolverConfiguration(
                kind=SolverKind.STOCHASTIC_SSA, t_end=50, observation_interval=1
            ),
            replicates=3,
            base_seed=99,
        )
        project.save_experiment(exp)
        outcomes = project.run_experiment(exp.id)
        assert len({o.record.result_hash for o in outcomes}) == 3
        for o in outcomes:
            assert project.reproduce(o.record.id).reproduced


def test_saved_records_are_immutable(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    with Project.create(tmp_path / "p", "x") as project:
        project.save_model(enzyme_model)
        project.save_model(enzyme_model)  # identical content is idempotent
        enzyme_model.graph.update_entity(
            enzyme_model.graph.entity_by_name("S").id, description="new"
        )
        with pytest.raises(ImmutableRecordError):
            project.save_model(enzyme_model)
        enzyme_model.version = 2
        project.save_model(enzyme_model)
        assert project.load_model(enzyme_model.id).version == 2
        assert project.load_model(enzyme_model.id, 1).version == 1

        exp = _enzyme_experiment(enzyme_model)
        project.save_experiment(exp)
        with pytest.raises(ImmutableRecordError):
            project.save_experiment(exp.model_copy(update={"replicates": 2}))
        child = exp.branch("more replicates", replicates=2)
        project.save_experiment(child)
        rows = project.db.query("SELECT parent_id FROM experiments WHERE id=?", (str(child.id),))
        assert rows[0]["parent_id"] == str(exp.id)


def test_corruption_is_detected(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    with Project.create(tmp_path / "p", "x") as project:
        project.save_model(enzyme_model)
        exp = _enzyme_experiment(enzyme_model)
        project.save_experiment(exp)
        record = project.run_experiment(exp.id)[0].record
        assert record.result_path is not None

        # Replace the stored result with another run's data: the run record no longer matches.
        other = project.run_experiment(exp.id)[1].result
        from vitalis.data.results_store import write_result

        write_result(project.root / record.result_path, other)
        with pytest.raises(ProjectError, match="does not match its run record"):
            project.load_result(record.id)

        # Truncated file.
        path = project.root / record.result_path
        path.write_bytes(path.read_bytes()[:100])
        with pytest.raises(Exception):  # noqa: B017 - pyarrow raises its own error types
            read_result(path)

        # Hand-edited model document.
        doc_path = project.root / "models" / str(enzyme_model.id) / "v1.json"
        doc_path.write_text(doc_path.read_text().replace('"S"', '"Substrate"'))
        with pytest.raises(ProjectError, match="hash"):
            project.load_model(enzyme_model.id)


def test_open_and_create_errors(tmp_path: Path) -> None:
    with pytest.raises(ProjectError):
        Project.open(tmp_path)
    Project.create(tmp_path / "p", "x").close()
    with pytest.raises(ProjectError):
        Project.create(tmp_path / "p", "again")


def test_result_integrity_metadata_required(tmp_path: Path) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    pq.write_table(pa.table({"time": [0.0]}), tmp_path / "x.parquet")
    with pytest.raises(ResultIntegrityError):
        read_result(tmp_path / "x.parquet")


def test_cli_demo_and_inspection(tmp_path: Path, capsys) -> None:  # type: ignore[no-untyped-def]
    root = tmp_path / "demo"
    assert main(["demo", str(root), "--replicates", "3"]) == 0
    out = capsys.readouterr().out
    assert "reproduced=True" in out
    assert main(["runs", str(root)]) == 0
    run_id = capsys.readouterr().out.split()[0]
    assert main(["show", str(root), run_id[:8]]) == 0
    assert "mechanism catalysis: vitalis.kinetics.mass_action@1.0.0" in capsys.readouterr().out
    assert main(["reproduce", str(root), run_id]) == 0
    with Project.open(root) as project:
        model_id = project.list_models()[0]["id"]
    assert main(["validate", str(root), model_id]) == 0


def test_cell_population_experiment_runs_stores_and_reproduces(tmp_path) -> None:  # type: ignore[no-untyped-def]
    from vitalis.biology.cellular.examples import build_resource_limited_population

    model = build_resource_limited_population()
    with Project.create(tmp_path / "p", "cells") as project:
        project.save_model(model)
        exp = ExperimentDefinition.for_model(
            model,
            name="cells",
            representation=Representation.CELL_POPULATION,
            solver=SolverConfiguration(
                kind=SolverKind.AGENT_BASED, t_end=8, observation_interval=1, time_unit="h"
            ),
            treatments=(
                ExperimentCondition(name="rich", initial_overrides={"Glucose": Q(4, "mM")}),
            ),
            base_seed=5,
        )
        project.save_experiment(exp)
        outcomes = project.run_experiment(exp.id)
        assert [o.record.status for o in outcomes] == ["completed", "completed"]
        stored = project.load_result(outcomes[0].record.id)
        assert stored.agents is not None
        assert stored.data_hash() == outcomes[0].result.data_hash()
        report = project.reproduce(outcomes[1].record.id)
        assert report.reproduced, report
