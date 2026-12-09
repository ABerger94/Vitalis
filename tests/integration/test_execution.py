"""Resumable execution, worker processes, parallel runs and the Sprint 2 CLI."""

from pathlib import Path

import pytest

from vitalis.app.main import main
from vitalis.application.experiments import (
    ExperimentCondition,
    ExperimentDefinition,
    run_experiment,
)
from vitalis.application.projects import Project
from vitalis.application.workers import ExperimentWorker
from vitalis.biology.molecular.examples import build_birth_death_model
from vitalis.domain.representation import Representation
from vitalis.domain.units import Q
from vitalis.simulation.engine import RunControl
from vitalis.simulation.events import Intervention
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

pytestmark = pytest.mark.integration


def _ssa_experiment(model, replicates: int = 2, t_end: float = 300) -> ExperimentDefinition:  # type: ignore[no-untyped-def]
    return ExperimentDefinition.for_model(
        model,
        name="noise",
        representation=Representation.COUNT,
        # 3000 observations -> three integration segments per run
        solver=SolverConfiguration(
            kind=SolverKind.STOCHASTIC_SSA, t_end=t_end, observation_interval=t_end / 3000
        ),
        treatments=(
            ExperimentCondition(
                name="pulse",
                interventions=(
                    Intervention(
                        time=Q(50, "s"), target="mRNA", operation="add", value=Q(30, "molecules")
                    ),
                ),
            ),
        ),
        replicates=replicates,
        base_seed=7,
    )


@pytest.fixture
def project(tmp_path: Path):  # type: ignore[no-untyped-def]
    with Project.create(tmp_path / "proj", "exec") as p:
        model = build_birth_death_model()
        p.save_model(model)
        exp = _ssa_experiment(model)
        p.save_experiment(exp)
        yield p, model, exp


def test_parallel_equals_sequential(project, registry) -> None:  # type: ignore[no-untyped-def]
    _, model, exp = project
    seq = run_experiment(exp, model, registry)
    par = run_experiment(exp, model, registry, workers=2)
    key = lambda o: (o.record.condition, o.record.replicate)  # noqa: E731
    assert [key(o) for o in seq] == [key(o) for o in par]
    assert [o.record.result_hash for o in seq] == [o.record.result_hash for o in par]
    assert all(o.record.status == "completed" for o in par)
    pulse = [o for o in par if o.record.condition == "pulse"]
    assert all(len(o.record.events) == 1 for o in pulse)


def test_interventions_absent_from_hash_when_empty(project) -> None:  # type: ignore[no-untyped-def]
    _, _, exp = project
    assert "interventions" not in exp.control.model_dump()
    assert "interventions" in exp.treatments[0].model_dump()


def test_cancel_keeps_checkpoint_and_resume_reproduces(project) -> None:  # type: ignore[no-untyped-def]
    p, _, exp = project
    control = RunControl()
    events: list[dict] = []  # type: ignore[type-arg]

    def on_event(e: dict) -> None:  # type: ignore[type-arg]
        events.append(e)
        if e["kind"] == "checkpoint":
            control.cancel()  # stop right after the first checkpoint of the first run

    stored = p.execute_runs(exp.id, control=control, checkpoint_every=1, on_event=on_event)
    assert stored == [] and p.list_runs(exp.id) == []
    assert events[-1]["kind"] == "run_cancelled"
    ckpt = p.checkpoint_path(exp.id, "control", 0)
    assert ckpt.exists()
    assert len(p.missing_runs(exp.id)) == 4

    events.clear()
    stored = p.execute_runs(exp.id, on_event=events.append)
    assert len(stored) == 4 and p.missing_runs(exp.id) == []
    first = next(e for e in events if e["kind"] == "run_started")
    assert first["resumed_from_s"] == pytest.approx(100.0)  # first segment end
    assert stored[0].record.resumed_from_s == pytest.approx(100.0)
    assert not ckpt.exists()
    for outcome in stored:
        assert p.reproduce(outcome.record.id).reproduced


def test_stale_checkpoint_is_discarded(project) -> None:  # type: ignore[no-untyped-def]
    p, _, exp = project
    control = RunControl()
    p.execute_runs(
        exp.id,
        control=control,
        checkpoint_every=1,
        on_event=lambda e: control.cancel() if e["kind"] == "checkpoint" else None,
    )
    ckpt = p.checkpoint_path(exp.id, "control", 0)
    import json

    doc = json.loads(ckpt.read_text())
    doc["context"]["config_hash"] = "something else"
    ckpt.write_text(json.dumps(doc))
    events: list[dict] = []  # type: ignore[type-arg]
    p.execute_runs(exp.id, plan=p.missing_runs(exp.id)[:1], on_event=events.append)
    assert events[0]["resumed_from_s"] is None


def test_experiment_worker_cancel_then_resume(project) -> None:  # type: ignore[no-untyped-def]
    p, model, _ = project
    exp = _ssa_experiment(model, replicates=3, t_end=3000)
    p.save_experiment(exp)
    root = str(p.root)

    worker = ExperimentWorker(root, str(exp.id), checkpoint_every=1)
    worker.start()
    seen: list[str] = []
    while worker.finished is None:
        for event in worker.poll(timeout=0.5):
            seen.append(event.kind)
            # pause mid-run: a checkpoint near the end of a run could be followed by the
            # next run starting (and being cancelled) before it saves any checkpoint
            if event.kind == "checkpoint" and event.data["time_s"] < 1500:
                worker.pause()
            if event.kind == "paused":
                worker.cancel()
    worker.wait(timeout=60)
    assert worker.finished.data["status"] == "cancelled"
    assert "paused" in seen
    assert len(p.missing_runs(exp.id)) > 0

    worker = ExperimentWorker(root, str(exp.id))
    worker.start()
    worker.wait(timeout=300)
    assert worker.finished is not None and worker.finished.data["status"] == "completed"
    assert p.missing_runs(exp.id) == []
    runs = p.list_runs(exp.id)
    assert len(runs) == 6 and any(r.resumed_from_s for r in runs)
    for r in runs:
        assert p.reproduce(r.id).reproduced


def test_cli_run_versions_diff_and_sensitivity(tmp_path: Path, enzyme_model, capsys) -> None:  # type: ignore[no-untyped-def]
    root = tmp_path / "cli"
    with Project.create(root, "cli") as p:
        p.save_model(enzyme_model)
        v2 = enzyme_model.next_version()
        b = v2.find_binding("catalysis")
        v2.bindings[b.id] = b.model_copy(update={"parameters": {"k": Q(20, "1/s")}})
        p.save_model(v2)
        exp = ExperimentDefinition.for_model(
            v2,
            name="enzyme v2",
            representation=Representation.CONCENTRATION,
            solver=SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=1),
            replicates=2,
            base_seed=3,
        )
        p.save_experiment(exp)

    assert main(["versions", str(root), "enzyme"]) == 0
    assert "derived from v1" in capsys.readouterr().out
    assert main(["diff", str(root), "enzyme"]) == 0
    assert "10.0 -> 20.0" in capsys.readouterr().out
    assert main(["run", str(root), "enzyme v2", "--workers", "2"]) == 0
    assert "recorded 2 runs (0 reused, 0 failed); 0 still missing" in capsys.readouterr().out
    assert main(["run", str(root), str(exp.id)[:8]]) == 0  # nothing left to run
    assert "recorded 0 runs" in capsys.readouterr().out
    assert main(["sensitivity", str(root), "enzyme v2", "-o", "max:ES"]) == 0
    out = capsys.readouterr().out
    assert "catalysis.k" in out and "max:ES" in out
    with pytest.raises(SystemExit):
        main(["run", str(root), "no such experiment"])
