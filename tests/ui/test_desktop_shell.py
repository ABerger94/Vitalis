"""Offscreen tests of the desktop shell (skipped when PySide6 is not installed)."""

import os
import sys
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
QtWidgets = pytest.importorskip("PySide6.QtWidgets")
pytest.importorskip("pyqtgraph")

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition  # noqa: E402
from vitalis.application.projects import Project  # noqa: E402
from vitalis.domain.representation import Representation  # noqa: E402
from vitalis.domain.units import Q  # noqa: E402
from vitalis.simulation.solvers import SolverConfiguration, SolverKind  # noqa: E402

pytestmark = pytest.mark.ui


@pytest.fixture(scope="module")
def app():  # type: ignore[no-untyped-def]
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.fixture
def slot_errors(monkeypatch):  # type: ignore[no-untyped-def]
    """Exceptions raised inside Qt slots go to sys.excepthook; collect them."""
    errors: list[BaseException] = []
    monkeypatch.setattr(sys, "excepthook", lambda _t, e, _tb: errors.append(e))
    return errors


@pytest.fixture
def window(app, tmp_path: Path, enzyme_model, slot_errors):  # type: ignore[no-untyped-def]
    from vitalis.ui.main_window import MainWindow

    root = tmp_path / "proj"
    with Project.create(root, "ui") as project:
        project.save_model(enzyme_model)
        exp = ExperimentDefinition.for_model(
            enzyme_model,
            name="kcat",
            representation=Representation.CONCENTRATION,
            solver=SolverConfiguration(kind=SolverKind.ODE, t_end=10, observation_interval=0.5),
            treatments=(
                ExperimentCondition(name="fast", parameter_overrides={"catalysis.k": Q(20, "1/s")}),
            ),
            base_seed=1,
        )
        project.save_experiment(exp)
        project.run_experiment(exp.id)
    w = MainWindow()
    w.open_project(root)
    w.show()
    app.processEvents()
    yield w
    w.close()
    app.processEvents()
    assert not slot_errors, slot_errors


def test_every_navigation_area_opens(window, app) -> None:  # type: ignore[no-untyped-def]
    from vitalis.ui.main_window import NAVIGATION

    assert NAVIGATION == ["Overview", "Explore", "Construct", "Simulate", "Discover", "Library"]
    for name in NAVIGATION:
        window.go(name)
        app.processEvents()
        assert window.stack.currentWidget() is window.workspaces[NAVIGATION.index(name)]


def test_construct_edit_validate_and_save_version(window, app) -> None:  # type: ignore[no-untyped-def]
    c = window.construct
    assert c.draft is not None and c.draft.version == 2 and not c.save_button.isEnabled()
    row = next(
        r for r in range(c.parameters.rowCount()) if c.parameters.item(r, 0).text() == "catalysis.k"
    )
    c.parameters.item(row, 1).setText("25")
    app.processEvents()
    assert c.save_button.isEnabled()
    assert "10.0 -> 25.0" in c.diff_view.toPlainText()
    assert c.issues.count() >= 1  # live validation ran
    # an invalid unit is reported, not silently accepted
    c.parameters.item(row, 2).setText("uM")
    app.processEvents()
    assert "units.inconsistent_rate_law" in c.validation_codes()
    assert not c.save_button.isEnabled() or c.issues.item(0).text().startswith("ERROR")
    c.parameters.item(row, 2).setText("1/s")
    app.processEvents()
    c.save_version()
    project = window.state.project
    model_id = str(c.saved.id)
    assert project.list_model_versions(model_id) == [1, 2]
    assert c.draft.version == 3


def test_simulate_creates_and_runs_experiment_in_worker(window, app) -> None:  # type: ignore[no-untyped-def]
    s = window.simulate
    window.go("Simulate")
    s.name.setText("UI experiment")
    s.t_end.setValue(5)
    s.interval.setValue(0.5)
    s.replicates.setValue(1)
    s.treatments.setPlainText("bolus: add S 50 uM at 2 s\nslow: catalysis.k = 5 1/s")
    definition = s.create_experiment()
    assert definition is not None
    assert [c.name for c in definition.treatments] == ["bolus", "slow"]
    assert s.selected_experiment_id() == str(definition.id)
    s.run_selected()
    deadline = time.monotonic() + 120
    while s.worker is not None and time.monotonic() < deadline:
        app.processEvents()
        time.sleep(0.02)
    assert s.worker is None, "worker did not finish"
    assert window.state.project.missing_runs(definition.id) == []
    assert "completed" in s.log.toPlainText()


def test_discover_plots_link_to_model_data(window, app) -> None:  # type: ignore[no-untyped-def]
    d = window.discover
    window.go("Discover")
    d.experiment_box.setCurrentIndex(d.experiment_box.findText("kcat"))
    app.processEvents()
    d.variable_box.setCurrentText("P")
    app.processEvents()
    assert set(d.curves) == {"control", "fast"}
    targets = []
    window.state.inspect_requested.connect(targets.append)
    d.inspect_curve("fast")
    assert targets and targets[-1].kind == "variable"
    assert targets[-1].payload["condition"] == "fast"
    assert targets[-1].payload["records"][0].condition == "fast"
    assert "P" in window.inspector.browser.toPlainText()

    d.observable.setText("max:ES")
    d.compare()
    assert d.comparison.rowCount() == 2
    d.start_sensitivity()
    d.wait_for_sensitivity(timeout=120)
    assert d.sensitivity.rowCount() == 3


@pytest.fixture
def population_window(app, tmp_path: Path, slot_errors):  # type: ignore[no-untyped-def]
    from vitalis.biology.cellular.examples import build_resource_limited_population
    from vitalis.ui.main_window import MainWindow

    model = build_resource_limited_population()
    root = tmp_path / "cells"
    with Project.create(root, "cells") as project:
        project.save_model(model)
        exp = ExperimentDefinition.for_model(
            model,
            name="cells",
            representation=Representation.CELL_POPULATION,
            solver=SolverConfiguration(
                kind=SolverKind.AGENT_BASED, t_end=6, observation_interval=0.5, time_unit="h"
            ),
            treatments=(
                ExperimentCondition(
                    name="impaired", parameter_overrides={"glycolysis.k": Q(0.2, "1/h")}
                ),
            ),
            base_seed=3,
        )
        project.save_experiment(exp)
        project.run_experiment(exp.id)
    w = MainWindow()
    w.open_project(root)
    w.show()
    app.processEvents()
    yield w
    w.close()
    app.processEvents()
    assert not slot_errors, slot_errors


def test_population_model_construct_simulate_discover(population_window, app) -> None:  # type: ignore[no-untyped-def]
    w = population_window
    c = w.construct
    assert c.representation.currentData() == Representation.CELL_POPULATION.value
    assert c.bridges.rowCount() == 2
    assert {c.bridges.item(r, 0).text() for r in range(2)} == {
        "ATP -> growth rate",
        "ATP -> death hazard",
    }
    assert not any(
        code.startswith(("population.", "bridge."))
        for code in c.validation_codes()
        if code != "bridge.experimental"
    )

    s = w.simulate
    s._sync_representation()
    assert s.representation.currentData() == Representation.CELL_POPULATION.value
    assert s.solver_kind.currentData() == SolverKind.AGENT_BASED.value
    assert s.coupling.isEnabled()
    s.name.setText("split cells")
    s.t_end.setValue(2)
    s.interval.setValue(1)
    s.coupling.setValue(0.25)
    split = s.create_experiment()
    assert split is not None
    assert split.solver.coupling_step == 0.25

    d = w.discover
    w.go("Discover")
    d.experiment_box.setCurrentIndex(d.experiment_box.findText("cells"))
    app.processEvents()
    d.variable_box.setCurrentText("Cells.count")
    app.processEvents()
    assert set(d.curves) == {"control", "impaired"}
    assert "Cell.volume" in [d.cell_variable.itemText(i) for i in range(d.cell_variable.count())]
    d.cell_variable.setCurrentText("ATP")
    d.cell_time.setValue(d.cell_time.maximum())
    app.processEvents()
    assert "cells ever lived" in d.lineage_summary.text()
    assert "6 h" in d.cell_time_label.text()
    d.inspect_curve("impaired")
    assert "Cells" in w.inspector.browser.toPlainText()


def test_construct_cites_evidence_through_the_dialog(population_window, app) -> None:  # type: ignore[no-untyped-def]
    from vitalis.ui.dialogs import EvidenceDialog

    c = population_window.construct
    assert c.evidence.rowCount() == 0
    dlg = EvidenceDialog(c.draft)
    dlg.target.setCurrentIndex(dlg.target.findText("bridge: ATP -> growth rate"))
    dlg.title.setText("Growth rate depends on energy charge")
    dlg.identifier.setText("doi:10.0000/example")
    dlg.status.setCurrentIndex(dlg.status.findData("partially_supported"))
    dlg._try_accept()
    assert dlg.result() == 1, dlg.error.text()
    target, rec, status = dlg.result_value
    c.draft.cite_evidence(target, rec, status)
    c._changed()
    assert c.evidence.rowCount() == 1
    assert "bridge 'ATP -> growth rate'" in c.evidence.item(0, 3).text()
    assert "evidence" in c.diff_view.toPlainText()
    row = next(
        r
        for r in range(c.bridges.rowCount())
        if c.bridges.item(r, 0).text() == "ATP -> growth rate"
    )
    assert c.bridges.item(row, 3).text() == "partially_supported"


def test_discover_sweep_tab_creates_and_maps_a_sweep(window, app, monkeypatch) -> None:  # type: ignore[no-untyped-def]
    from vitalis.ui.workspaces import discover as discover_module

    d = window.discover
    window.go("Discover")
    d.experiment_box.setCurrentIndex(d.experiment_box.findText("kcat"))
    app.processEvents()
    assert "not a sweep" in d.sweep_status.text()
    d.sweep_axis1.setText("catalysis.k=nonsense")
    assert d.create_sweep() is None and "Cannot create" in d.sweep_status.text()
    d.sweep_axis1.setText("catalysis.k=2:20:3:log 1/s")
    d.sweep_axis2.setText("S=10,50 uM")
    d.sweep_name.setText("grid")
    sweep = d.create_sweep()
    assert sweep is not None and len(sweep.treatments) == 6
    project = window.state.project
    outcomes = project.run_experiment(sweep.id)
    assert sum(o.record.reused_from is not None for o in outcomes) == 1  # the control
    window.state.runs_changed.emit()
    d.experiment_box.setCurrentIndex(d.experiment_box.findText("grid"))
    app.processEvents()
    d.sweep_observable.setText("final:P")
    d.draw_sweep()
    assert d.grid is not None and d.grid.mean.shape == (3, 2) and d.grid.complete
    assert d.sweep_image.image is not None and d.sweep_image.image.shape == (3, 2)
    targets = []
    window.state.inspect_requested.connect(targets.append)
    condition = d.select_sweep_point(2, 1)
    assert condition == "catalysis.k=20 1/s, S=50 uM"
    assert len(d.curves) == 7  # within MAX_PLOTTED_CONDITIONS every condition is drawn
    monkeypatch.setattr(discover_module, "MAX_PLOTTED_CONDITIONS", 3)
    d.redraw()
    assert set(d.curves) == {"control", condition}
    assert targets and targets[-1].payload["condition"] == condition
    assert d.select_sweep_point(5, 5) is None


def test_review_state_is_visible_in_inspector_and_discover(app) -> None:  # type: ignore[no-untyped-def]
    """Sprint A1: review levels, provenance and evidence context reach the user."""
    from vitalis.application.reviews import status_of
    from vitalis.biology.molecular.examples import build_enzyme_kinetics_model
    from vitalis.domain.evidence import EvidenceStatus
    from vitalis.domain.model import MechanismBinding
    from vitalis.domain.review import ReviewLevel, RunReview
    from vitalis.ui.dialogs import JsonDialog
    from vitalis.ui.inspector import binding_html, evidence_html, run_review_text
    from vitalis.ui.workspaces.discover import review_banner

    model = build_enzyme_kinetics_model()
    b = model.find_binding("catalysis")
    b.evidence_status = EvidenceStatus.EXPERIMENTAL
    status = status_of(model, [])
    review = next(c for c in status.components if c.component_id == b.id)
    html = binding_html(model, b, None, review)
    assert "unreviewed" in html and "speculative" in html and "parameter sources" in html
    (scheme,) = model.graph.evidence
    ev = evidence_html(model, scheme)
    assert "not recorded" in ev and "binding" in ev  # no context yet; cited by bindings

    run_review = RunReview.from_status(status)
    banner = review_banner([type("R", (), {"review": run_review})()])  # type: ignore[list-item]
    assert (
        banner.count("Unreviewed") == 1 and "speculative components: binding 'catalysis'" in banner
    )
    assert run_review.level is ReviewLevel.UNREVIEWED
    assert "not recorded" in run_review_text(type("R", (), {"review": None})())  # type: ignore[arg-type]

    base = b.model_dump(mode="json")
    dlg = JsonDialog(
        "p", "", {"parameter_sources": {}}, lambda d: MechanismBinding.model_validate({**base, **d})
    )
    dlg.editor.setPlainText('{"parameter_sources": {"k": {}}}')
    dlg._try_accept()
    assert "exactly one" in dlg.error.text()  # invalid provenance is shown, not accepted
    dlg.editor.setPlainText('{"parameter_sources": {"k": {"assumption": "illustrative"}}}')
    dlg._try_accept()
    assert dlg.result_value.parameter_sources["k"].assumption == "illustrative"


@pytest.fixture
def hair_window(app, tmp_path: Path, slot_errors):  # type: ignore[no-untyped-def]
    from vitalis.biology.hair.telogen_effluvium import build_telogen_effluvium, trigger
    from vitalis.ui.main_window import MainWindow

    model = build_telogen_effluvium(follicles=500)
    root = tmp_path / "hair"
    with Project.create(root, "hair") as project:
        project.save_model(model)
        exp = ExperimentDefinition.for_model(
            model,
            name="effluvium",
            representation=Representation.UNIT_POPULATION,
            solver=SolverConfiguration(
                kind=SolverKind.UNIT_EVENTS,
                t_end=120,
                observation_interval=10,
                time_unit="day",
                snapshot_every=3,
                record_sojourns=True,
            ),
            treatments=(
                ExperimentCondition(name="trigger", interventions=(trigger(Q(20, "day")),)),
            ),
            base_seed=3,
        )
        project.save_experiment(exp)
        project.run_experiment(exp.id)
    w = MainWindow()
    w.open_project(root)
    w.show()
    app.processEvents()
    yield w
    w.close()
    app.processEvents()
    assert not slot_errors, slot_errors


def test_unit_population_construct_simulate_discover(hair_window, app) -> None:  # type: ignore[no-untyped-def]
    w = hair_window
    assert w.construct.representation.currentData() == Representation.UNIT_POPULATION.value
    s = w.simulate
    s._sync_representation()
    assert s.representation.currentData() == Representation.UNIT_POPULATION.value
    assert s.solver_kind.currentData() == SolverKind.UNIT_EVENTS.value
    assert not s.coupling.isEnabled()

    d = w.discover
    w.go("Discover")
    d.experiment_box.setCurrentIndex(d.experiment_box.findText("effluvium"))
    app.processEvents()
    d.variable_box.setCurrentText("Scalp follicles.shedding (cumulative)")
    app.processEvents()
    assert set(d.curves) == {"control", "trigger"}
    names = [d.cell_variable.itemText(i) for i in range(d.cell_variable.count())]
    assert names[:2] == ["phase", "phase_age"] and "unit_id" not in names
    d.cell_variable.setCurrentText("phase")
    d.cell_time.setValue(d.cell_time.maximum())
    app.processEvents()
    assert "anagen" in d.lineage_summary.text()
    d.cell_variable.setCurrentText("phase_age")
    app.processEvents()
    assert "sojourns recorded" in d.lineage_summary.text()


def test_entity_dialog_builds_a_categorical_unit(app) -> None:  # type: ignore[no-untyped-def]
    from vitalis.domain.entities import StateKind
    from vitalis.ui.dialogs import EntityDialog

    dlg = EntityDialog()
    dlg.name.setText("Follicle")
    dlg.type.setCurrentText("structure")
    assert not dlg.states.isHidden()
    dlg.states.setText("anagen, catagen, telogen, latency")
    entity = dlg.build()
    spec = entity.state_schema["phase"]
    assert spec.kind is StateKind.CATEGORICAL
    assert spec.values == ("anagen", "catagen", "telogen", "latency")
