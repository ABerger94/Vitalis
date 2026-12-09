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
