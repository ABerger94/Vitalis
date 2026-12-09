"""Sprint 8: sweep grids, run reuse by content key, the observable cache, schema v2."""

from __future__ import annotations

import itertools
import shutil
import sqlite3
from pathlib import Path

import numpy as np
import pytest

from vitalis.app.main import main
from vitalis.application import projects as projects_module
from vitalis.application.experiments import ExperimentDefinition
from vitalis.application.projects import Project
from vitalis.biology.molecular.examples import build_birth_death_model
from vitalis.data.database import SCHEMA_VERSION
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
def test_old_projects_migrate_without_vouching_for_unkeyed_runs(tmp_path: Path) -> None:
    root = tmp_path / "golden"
    shutil.copytree(GOLDEN, root)  # never open the original in place
    with sqlite3.connect(root / "project.db") as conn:
        assert conn.execute("PRAGMA user_version").fetchone()[0] < 2
    with Project.open(root) as project:
        # the code that computed the golden runs is unknown: they are never reused
        assert project.db.query("SELECT run_id FROM run_keys") == []
        exp = project.list_experiments()[0]["id"]
        fresh = project.load_experiment(exp).branch("again")
        project.save_experiment(fresh)
        outs = project.run_experiment(fresh.id)
        assert outs and all(o.record.reused_from is None for o in outs)
        # ... but runs simulated now are indexed, and the golden runs still reproduce
        assert len(project.db.query("SELECT run_id FROM run_keys")) == len(outs)
    with sqlite3.connect(root / "project.db") as conn:
        assert conn.execute("PRAGMA user_version").fetchone()[0] == SCHEMA_VERSION


def test_v2_keys_and_cached_values_are_dropped_on_upgrade(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    root = tmp_path / "p"
    base = _base(enzyme_model)
    with Project.create(root, "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(base)
        (o,) = project.run_experiment(base.id)
        project.observable_values(base.id, "final:P")
    with sqlite3.connect(root / "project.db") as conn:
        conn.execute("PRAGMA user_version = 2")
        conn.commit()
    conn.close()
    with Project.open(root) as project:
        assert project.db.query("SELECT * FROM run_keys") == []
        assert project.db.query("SELECT * FROM observable_cache") == []
        assert project.get_run(o.record.id).status == "completed"  # runs are untouched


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


# -- audit: what the cache keys must include ---------------------------------------------
def _project_with_base(tmp_path: Path, model):  # type: ignore[no-untyped-def]
    base = _base(model)
    project = Project.create(tmp_path / "p", "p")
    project.save_model(model)
    project.save_experiment(base)
    (src,) = project.run_experiment(base.id)
    return project, base, src


def test_changed_simulation_code_is_never_reused(tmp_path: Path, enzyme_model, monkeypatch) -> None:  # type: ignore[no-untyped-def]
    project, base, _ = _project_with_base(tmp_path, enzyme_model)
    with project:
        monkeypatch.setattr(projects_module, "simulation_code_fingerprint", lambda: "edited")
        branch = base.branch("after an edit")
        project.save_experiment(branch)
        (o,) = project.run_experiment(branch.id)
        assert o.record.reused_from is None  # same version string, different code


def test_changed_environment_is_never_reused(tmp_path: Path, enzyme_model, monkeypatch) -> None:  # type: ignore[no-untyped-def]
    project, base, src = _project_with_base(tmp_path, enzyme_model)
    with project:
        real = projects_module.SoftwareEnvironment.capture()
        other = real.model_copy(update={"numpy_version": "0.0.0"})
        monkeypatch.setattr(
            projects_module.SoftwareEnvironment, "capture", classmethod(lambda cls: other)
        )
        branch = base.branch("other numpy")
        project.save_experiment(branch)
        assert project.find_reusable(branch, enzyme_model, "control", 0, src.record.seed) is None


def test_runs_completed_from_a_checkpoint_are_not_indexed(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    project, base, src = _project_with_base(tmp_path, enzyme_model)
    with project:
        resumed = src.record.model_copy(
            update={
                "id": projects_module.new_id(),
                "resumed_from_s": 1.0,
                "experiment_id": base.id,
                "replicate": 1,
                "result_path": None,
            }
        )
        project.record_outcome(base, projects_module.RunOutcome(record=resumed, result=src.result))
        keyed = {r["run_id"] for r in project.db.query("SELECT run_id FROM run_keys")}
        assert str(resumed.id) not in keyed and str(src.record.id) in keyed


def test_changed_observable_code_invalidates_cached_values(
    tmp_path: Path, enzyme_model, monkeypatch
) -> None:  # type: ignore[no-untyped-def]
    project, base, _ = _project_with_base(tmp_path, enzyme_model)
    with project:
        calls = []
        original = metrics.Observable.evaluate

        def counting(self, result):  # type: ignore[no-untyped-def]
            calls.append(1)
            return original(self, result)

        monkeypatch.setattr(metrics.Observable, "evaluate", counting)
        project.observable_values(base.id, "final:P")
        project.observable_values(base.id, "final:P")
        assert len(calls) == 1
        monkeypatch.setattr(projects_module, "observable_code_fingerprint", lambda: "fixed")
        project.observable_values(base.id, "final:P")
        assert len(calls) == 2


# -- audit: sweep construction ----------------------------------------------------------
def test_invalid_sweeps_are_refused_before_running(enzyme_model, registry) -> None:  # type: ignore[no-untyped-def]
    base = _base(enzyme_model)
    for spec, problem in [
        ("catalysis.kk=1,2 1/s", "unknown parameter"),
        ("catalysis.k=-1,2 1/s", "non-negative"),
        ("catalysis.k=1,2 uM", "dimensions"),
        ("Sx=1,2 uM", "Sx"),
    ]:
        with pytest.raises(ValueError, match=problem):
            make_sweep(base, "bad", [parse_axis(spec)], model=enzyme_model, registry=registry)
    with pytest.raises(ValueError, match="repeats a value"):
        make_sweep(base, "dup", [parse_axis("catalysis.k=1,1 1/s")])
    ok = make_sweep(
        base, "ok", [parse_axis("catalysis.k=1,2 1/s")], model=enzyme_model, registry=registry
    )
    assert len(ok.treatments) == 2


def test_close_values_get_distinct_exact_enough_labels(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    sweep = make_sweep(
        _base(enzyme_model), "close", [parse_axis("catalysis.k=1.0000001,1.0000002 1/s")]
    )
    names = [t.name for t in sweep.treatments]
    assert names == ["catalysis.k=1.0000001 1/s", "catalysis.k=1.0000002 1/s"]
    assert sweep.treatments[1].parameter_overrides["catalysis.k"].value == 1.0000002


def test_grid_layout_is_checked_against_the_overrides(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    sweep = make_sweep(_base(enzyme_model), "s", [parse_axis("catalysis.k=1,2 1/s")])
    swapped = sweep.model_copy(update={"treatments": sweep.treatments[::-1]})
    with pytest.raises(ValueError, match="grid value"):
        grid_conditions(swapped)


# -- audit: statistics account for every planned run -------------------------------------
def test_undefined_failed_and_missing_runs_are_counted(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    root_exp = _base(enzyme_model)
    base = root_exp.branch("reps", replicates=2)
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(root_exp)
        project.save_experiment(base)
        # S = 0 uM: P never changes, so time_to(0.5):P is undefined there
        sweep = make_sweep(base, "s", [parse_axis("S=0,50,100 uM")])
        project.save_experiment(sweep)
        plan = [p for p in sweep.planned_runs() if p[0] != "S=100 uM" or p[1] == 0]
        outs = project.execute_runs(sweep.id, plan=plan)
        assert len(outs) == 7
        grid = sweep_grid(project, sweep.id, "time_to(0.5):P")
        assert list(grid.n) == [0, 2, 1]
        assert list(grid.n_undefined) == [2, 0, 0]
        assert list(grid.n_missing) == [0, 0, 1]
        assert list(grid.n_failed) == [0, 0, 0]
        assert not grid.complete and grid.incomplete((2,)) and not grid.incomplete((1,))
        assert np.isnan(grid.mean[0])
        notes = " ".join(grid.caveats())
        assert "undefined" in notes and "not yet executed" in notes and "time_to" in notes
        assert "common random numbers" in notes
        rows = grid.to_csv().splitlines()
        assert rows[0].endswith("n,n_undefined,n_failed,n_missing")
        assert rows[1].split(",")[-4:] == ["0", "2", "0", "0"]


def test_grid_values_match_an_independent_ode_solution(tmp_path: Path, enzyme_model) -> None:  # type: ignore[no-untyped-def]
    """Oracle: E + S <-> ES -> E + P written out by hand and solved with SciPy's Radau."""
    from scipy.integrate import solve_ivp

    base = _base(enzyme_model)
    sweep = make_sweep(
        base, "oracle", [parse_axis("catalysis.k=2,10 1/s"), parse_axis("S=10,50,100 uM")]
    )
    with Project.create(tmp_path / "p", "p") as project:
        project.save_model(enzyme_model)
        project.save_experiment(base)
        project.save_experiment(sweep)
        project.run_experiment(sweep.id)
        final_p = sweep_grid(project, sweep.id, "final:P")
        max_es = sweep_grid(project, sweep.id, "max:ES")
        for (i, kcat), (j, s0) in itertools.product(
            enumerate(final_p.axis_values(0)), enumerate(final_p.axis_values(1))
        ):

            def rhs(_t, y, kcat=kcat, kb=1.0, ku=1.0):  # type: ignore[no-untyped-def]
                # binding 1e6 1/(M*s) = 1 1/(uM*s); unbinding 1 1/s
                e, s, es, _p = y
                bind, unbind, cat = kb * e * s, ku * es, kcat * es
                return [-bind + unbind + cat, -bind + unbind, bind - unbind - cat, cat]

            t = np.arange(0, 10.0001, 0.5)
            sol = solve_ivp(
                rhs, (0, 10), [1.0, s0, 0.0, 0.0], method="Radau", t_eval=t,
                rtol=1e-11, atol=1e-13,
            )  # fmt: skip
            assert final_p.mean[i, j] == pytest.approx(sol.y[3, -1], rel=1e-5, abs=1e-9)
            assert max_es.mean[i, j] == pytest.approx(sol.y[2].max(), rel=1e-5, abs=1e-9)


def test_replicate_seeds_do_not_depend_on_the_replicate_count(enzyme_model) -> None:  # type: ignore[no-untyped-def]
    # what makes a sweep's control (and any branch with more replicates) reusable
    base = _base(enzyme_model).branch("two", replicates=2)
    assert base.replicate_seeds() == base.branch("seven", replicates=7).replicate_seeds()[:2]
