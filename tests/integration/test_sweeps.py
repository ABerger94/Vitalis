"""Sprint 8: sweep grids, run reuse by content key, the observable cache, schema v2."""

from __future__ import annotations

import shutil
import sqlite3
from pathlib import Path

import numpy as np
import pytest

from vitalis.app.main import main
from vitalis.application.experiments import ExperimentDefinition
from vitalis.application.projects import Project
from vitalis.biology.molecular.examples import build_birth_death_model
from vitalis.discovery import metrics
from vitalis.discovery.sweeps import (
    MAX_GRID_POINTS,
    grid_conditions,
    make_sweep,
    parse_axis,
    sweep_grid,
)
from vitalis.domain.representation import Representation
from vitalis.simulation.solvers import SolverConfiguration, SolverKind

GOLDEN = Path(__file__).resolve().parents[1] / "data" / "golden_project"


def _base(model, **kw) -> ExperimentDefinition:  # type: ignore[no-untyped-def]
    return ExperimentDefinition.for_model(
        model,
        name="base",
        representation=Representation.CONCENTRATION,
        solver=SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=0.5),
        base_seed=11,
        **kw,
    )


# -- axes and grids ---------------------------------------------------------------------
def test_parse_axis_ranges_and_lists() -> None:
    a = parse_axis("catalysis.k=1:100:3:log 1/s")
    assert a.reference == "catalysis.k" and a.log
    assert [q.value for q in a.values] == pytest.approx([1, 10, 100])
    assert {q.unit for q in a.values} == {"1/s"}
    b = parse_axis(" S = 10,50,100 uM ")
    assert b.reference == "S" and not b.log
    assert [q.value for q in b.values] == [10, 50, 100]
    assert parse_axis("x.y=0:1:3 1").values[1].value == pytest.approx(0.5)
    for bad in ("catalysis.k", "k=1:2 1/s", "k=a,b 1/s", "k=1:2:x 1/s", "k=1:2:3"):
        with pytest.raises(ValueError):
            parse_axis(bad)


def test_sweep_grid_layout_is_row_major(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    base = _base(enzyme_model)
    sweep = make_sweep(base, "s", [parse_axis("catalysis.k=1,2,3 1/s"), parse_axis("S=10,20 uM")])
    names = grid_conditions(sweep)
    assert names.shape == (3, 2)
    assert names[2, 0] == "catalysis.k=3 1/s, S=10 uM"
    t = {c.name: c for c in sweep.treatments}[str(names[1, 1])]
    assert t.parameter_overrides["catalysis.k"].value == 2
    assert t.initial_overrides["S"].value == 20
    # the sweep survives serialization (axes are part of the definition and its hash)
    again = ExperimentDefinition.model_validate_json(sweep.model_dump_json())
    assert again.sweep == sweep.sweep and again.config_hash() == sweep.config_hash()
    assert "sweep" not in base.model_dump()  # unset: old definitions keep their hashes
    with pytest.raises(ValueError, match="different reference"):
        make_sweep(base, "dup", [parse_axis("S=1,2 uM"), parse_axis("S=3 uM")])
    big = int(MAX_GRID_POINTS**0.5) + 1
    with pytest.raises(ValueError, match="grid points"):
        make_sweep(
            base,
            "big",
            [parse_axis(f"catalysis.k=1:2:{big} 1/s"), parse_axis(f"S=1:2:{big} uM")],
        )


def test_sweep_grid_statistics_over_replicates(tmp_path: Path, registry) -> None:  # type: ignore[no-untyped-def]
    model = build_birth_death_model()
    base = ExperimentDefinition.for_model(
        model,
        name="bd",
        representation=Representation.COUNT,
        solver=SolverConfiguration(
            kind=SolverKind.STOCHASTIC_SSA, t_end=20, observation_interval=1
        ),
        replicates=4,
        base_seed=5,
    )
    ref = next(iter(model.bindings.values())).label
    param = next(iter(next(iter(model.bindings.values())).parameters))
    unit = next(iter(model.bindings.values())).parameters[param].unit
    sweep = make_sweep(base, "bd sweep", [parse_axis(f"{ref}.{param}=1,4 {unit}")])
    with Project.create(tmp_path / "p", "p", registry) as project:
        project.save_model(model)
        project.save_experiment(base)
        project.save_experiment(sweep)
        project.run_experiment(sweep.id)
        var = project.load_result(project.list_runs(sweep.id)[0].id).variables[0].name
        grid = sweep_grid(project, sweep.id, f"final:{var}")
        assert grid.complete and grid.mean.shape == (2,)
        assert list(grid.n) == [4, 4] and grid.control_n == 4
        for i, condition in enumerate(grid.conditions):
            values = [
                v for r, v in project.observable_values(sweep.id, f"final:{var}")
                if r.condition == condition
            ]  # fmt: skip
            assert grid.mean[i] == pytest.approx(np.mean(values))
            assert grid.se[i] == pytest.approx(np.std(values, ddof=1) / 2)
        csv = grid.to_csv().splitlines()
        assert len(csv) == 3 and csv[0].startswith(f"{ref}.{param},condition,mean")


# -- run reuse ---------------------------------------------------------------------------
def test_identical_runs_are_reused_and_reproduce(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    base = _base(enzyme_model)
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(base)
        (src,) = project.run_experiment(base.id)
        sweep = make_sweep(base, "k", [parse_axis("catalysis.k=5,10 1/s")])
        project.save_experiment(sweep)
        out = {o.record.condition: o for o in project.run_experiment(sweep.id)}
        # the control repeats the base's control (same seed, no overrides); k=5 is new
        control = out["control"].record
        assert control.reused_from == src.record.id
        assert control.result_hash == src.record.result_hash
        assert control.result_path == src.record.result_path
        assert control.wall_time_s == 0
        assert out["catalysis.k=5 1/s"].record.reused_from is None
        assert project.reproduce(control.id).reproduced
        # reusing a reused run points at the original simulation
        again = make_sweep(base, "k again", [parse_axis("catalysis.k=5 1/s")])
        project.save_experiment(again)
        out2 = {o.record.condition: o.record for o in project.run_experiment(again.id)}
        assert out2["control"].reused_from == src.record.id
        assert out2["catalysis.k=5 1/s"].reused_from == out["catalysis.k=5 1/s"].record.id
        audit = project.db.query("SELECT detail FROM audit_log WHERE detail LIKE '%reused%'")
        assert audit


def test_no_reuse_when_inputs_differ(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    base = _base(enzyme_model)
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(base)
        project.run_experiment(base.id)
        variants = [
            base.branch("rtol", solver=base.solver.model_copy(update={"rtol": 1e-9})),
            base.branch("seed", base_seed=12),
            base.branch("t_end", solver=base.solver.model_copy(update={"t_end": 12})),
        ]
        for v in variants:
            project.save_experiment(v)
            (o,) = project.run_experiment(v.id)
            assert o.record.reused_from is None, v.name
        v2 = enzyme_model.next_version()
        project.save_model(v2)
        newer = ExperimentDefinition.for_model(
            v2,
            name="v2",
            representation=base.representation,
            solver=base.solver,
            base_seed=base.base_seed,
        )
        project.save_experiment(newer)
        (o,) = project.run_experiment(newer.id)
        # a new model version is reused exactly when its content hash is unchanged
        same = o.record.model_hash == project.list_runs(base.id)[0].model_hash
        assert (o.record.reused_from is not None) == same
        fresh = base.branch("fresh")
        project.save_experiment(fresh)
        (o,) = project.run_experiment(fresh.id, reuse=False)
        assert o.record.reused_from is None


# -- observable cache ----------------------------------------------------------------------
def test_observable_values_are_cached(tmp_path: Path, enzyme_model, monkeypatch) -> None:  # type: ignore[no-untyped-def]
    base = _base(enzyme_model)
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(base)
        project.run_experiment(base.id)
        calls = []
        original = metrics.Observable.evaluate

        def counting(self, result):  # type: ignore[no-untyped-def]
            calls.append(str(self))
            return original(self, result)

        monkeypatch.setattr(metrics.Observable, "evaluate", counting)
        first = project.observable_values(base.id, "final:P")
        assert calls == ["final:P"]
        second = project.observable_values(base.id, " final:P ")  # normalized spec
        assert calls == ["final:P"] and first[0][1] == second[0][1]
        project.observable_values(base.id, "time_to(0.5):P")
        assert len(calls) == 2


# -- schema migration ----------------------------------------------------------------------
def test_v1_project_migrates_and_backfills_run_keys(tmp_path: Path) -> None:
    root = tmp_path / "golden"
    shutil.copytree(GOLDEN, root)  # never open the original in place
    with sqlite3.connect(root / "project.db") as conn:
        assert conn.execute("PRAGMA user_version").fetchone()[0] < 2
    with Project.open(root) as project:
        completed = [r for r in project.list_runs() if r.status == "completed"]
        keys = project.db.query("SELECT run_id FROM run_keys")
        assert {k["run_id"] for k in keys} == {str(r.id) for r in completed}
        # a re-run of a golden experiment reuses its recorded runs
        exp = project.list_experiments()[0]["id"]
        fresh = project.load_experiment(exp).branch("again")
        project.save_experiment(fresh)
        outs = project.run_experiment(fresh.id)
        assert outs and all(o.record.reused_from is not None for o in outs)
    with sqlite3.connect(root / "project.db") as conn:
        assert conn.execute("PRAGMA user_version").fetchone()[0] == 2


# -- CLI -------------------------------------------------------------------------------------
def test_cli_sweep_and_map(tmp_path: Path, enzyme_model, capsys) -> None:  # type: ignore[no-untyped-def]
    root = tmp_path / "p"
    base = _base(enzyme_model)
    with Project.create(root, "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(base)
        project.run_experiment(base.id)
    args = ["sweep", str(root), "base", "grid"]
    assert main([*args, "--axis", "catalysis.k=1:20:3:log 1/s", "--axis", "S=10,50 uM"]) == 0
    assert "3 x 2 grid" in capsys.readouterr().out
    assert main(["sweep", str(root), "base", "bad", "--axis", "nonsense"]) == 2
    assert main(["run", str(root), "grid"]) == 0
    assert "(1 reused, 0 failed)" in capsys.readouterr().out
    assert main(["sweep-map", str(root), "grid", "-o", "final:P"]) == 0
    out = capsys.readouterr().out
    assert "catalysis.k \\ S" in out and "control" in out
    csv = tmp_path / "grid.csv"
    assert main(["sweep-map", str(root), "grid", "-o", "final:P", "--csv", str(csv)]) == 0
    assert len(csv.read_text().splitlines()) == 7
    assert main(["sweep-map", str(root), "base", "-o", "final:P"]) == 2
