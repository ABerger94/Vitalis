"""Simulate: design experiments and execute them in a background worker process.

The UI thread only polls the worker's event queue (every 100 ms), so the application
stays responsive however long a simulation runs (MVP criterion 15).
"""

from __future__ import annotations

import time

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QComboBox,
    QDoubleSpinBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from vitalis.application.experiments import ExperimentCondition, ExperimentDefinition
from vitalis.application.parsing import parse_intervention, parse_overrides
from vitalis.application.workers import ExperimentWorker, WorkerEvent
from vitalis.domain.representation import Representation
from vitalis.simulation.factory import DEFAULT_SOLVER, suggested_representation
from vitalis.simulation.solvers import SolverConfiguration, SolverKind
from vitalis.ui.state import AppState
from vitalis.ui.widgets import heading, hint


def parse_conditions(text: str) -> tuple[ExperimentCondition, ...]:
    """One treatment per line: ``name: ref = value unit; ...; add S 5 uM at 10 s``."""
    conditions = []
    for line in filter(None, (ln.strip() for ln in text.splitlines())):
        if ":" not in line:
            raise ValueError(f"expected 'name: overrides' in line '{line}'")
        name, spec = (s.strip() for s in line.split(":", 1))
        assignments, interventions = [], []
        for part in filter(None, (p.strip() for p in spec.split(";"))):
            if part.split()[0].lower() in ("set", "add", "multiply") and " at " in part:
                interventions.append(parse_intervention(part))
            else:
                assignments.append(part)
        params, initial = parse_overrides(";".join(assignments))
        conditions.append(
            ExperimentCondition(
                name=name,
                parameter_overrides=params,
                initial_overrides=initial,
                interventions=tuple(interventions),
            )
        )
    return tuple(conditions)


class SimulateWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        self.worker: ExperimentWorker | None = None
        self.started_at = 0.0
        self.paused = False
        self.timer = QTimer(self)
        self.timer.setInterval(100)
        self.timer.timeout.connect(self._poll)

        layout = QVBoxLayout(self)
        layout.addWidget(heading("Simulate"))
        split = QSplitter(Qt.Orientation.Horizontal)

        # --- experiment design ---------------------------------------------------------
        design = QGroupBox("New experiment")
        form = QFormLayout(design)
        self.name = QLineEdit("Experiment")
        self.hypothesis = QLineEdit()
        self.hypothesis.setPlaceholderText("What do you expect, and why?")
        self.model_box = QComboBox()
        self.representation = QComboBox()
        for r in Representation:
            self.representation.addItem(r.value, r.value)
        self.solver_kind = QComboBox()
        for k in SolverKind:
            self.solver_kind.addItem(k.value, k.value)
        self.representation.currentIndexChanged.connect(self._sync_solver)
        self.model_box.currentIndexChanged.connect(self._sync_representation)
        self.t_end = QDoubleSpinBox()
        self.t_end.setRange(1e-6, 1e9)
        self.t_end.setDecimals(3)
        self.t_end.setValue(30)
        self.interval = QDoubleSpinBox()
        self.interval.setRange(1e-6, 1e9)
        self.interval.setDecimals(3)
        self.interval.setValue(0.5)
        self.time_unit = QComboBox()
        self.time_unit.addItems(["s", "min", "h", "day", "week", "month", "year"])
        self.coupling = QDoubleSpinBox()
        self.coupling.setRange(0.0, 1e9)
        self.coupling.setDecimals(4)
        self.coupling.setSpecialValueText("coupled (exact)")
        self.coupling.setToolTip(
            "Cell populations only. 0 integrates cells and medium as one coupled system. "
            "A positive step (in the duration's time unit) uses operator splitting: cells "
            "integrate independently between medium updates - much faster for large "
            "populations, with an error that falls as the square of the step."
        )
        self.replicates = QSpinBox()
        self.replicates.setRange(1, 10000)
        self.seed = QSpinBox()
        self.seed.setRange(0, 2_000_000_000)
        self.seed.setValue(1)
        self.treatments = QPlainTextEdit()
        self.treatments.setPlaceholderText(
            "One treatment per line, e.g.\n"
            "fast catalysis: catalysis.k = 20 1/s\n"
            "low substrate: S = 10 uM\n"
            "bolus: add S 50 uM at 10 s"
        )
        self.treatments.setMaximumHeight(110)
        self.create_button = QPushButton("Create experiment")
        self.create_button.clicked.connect(self.create_experiment)
        time_row = QHBoxLayout()
        time_row.addWidget(self.t_end)
        time_row.addWidget(QLabel("every"))
        time_row.addWidget(self.interval)
        time_row.addWidget(self.time_unit)
        for label, w in (
            ("Name", self.name),
            ("Hypothesis", self.hypothesis),
            ("Model", self.model_box),
            ("Representation", self.representation),
            ("Solver", self.solver_kind),
        ):
            form.addRow(label, w)
        form.addRow("Duration", time_row)
        form.addRow("Coupling step", self.coupling)
        form.addRow("Replicates", self.replicates)
        form.addRow("Base seed", self.seed)
        form.addRow("Treatments", self.treatments)
        form.addRow(
            hint(
                "The control uses the model as saved. Definitions are immutable once "
                "created; create a new experiment to change them."
            )
        )
        form.addRow(self.create_button)
        split.addWidget(design)

        # --- execution ------------------------------------------------------------------
        run_box = QGroupBox("Run")
        run_layout = QVBoxLayout(run_box)
        self.experiments = QListWidget()
        run_layout.addWidget(QLabel("Experiments"))
        run_layout.addWidget(self.experiments)
        buttons = QHBoxLayout()
        self.run_button = QPushButton("Run missing runs")
        self.pause_button = QPushButton("Pause")
        self.cancel_button = QPushButton("Cancel")
        for b in (self.run_button, self.pause_button, self.cancel_button):
            buttons.addWidget(b)
        run_layout.addLayout(buttons)
        self.overall = QProgressBar()
        self.current = QProgressBar()
        run_layout.addWidget(QLabel("Overall"))
        run_layout.addWidget(self.overall)
        run_layout.addWidget(QLabel("Current run"))
        run_layout.addWidget(self.current)
        self.metrics = QLabel("Idle")
        run_layout.addWidget(self.metrics)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        run_layout.addWidget(self.log)
        split.addWidget(run_box)
        split.setSizes([520, 520])
        layout.addWidget(split)

        self.run_button.clicked.connect(self.run_selected)
        self.pause_button.clicked.connect(self.toggle_pause)
        self.cancel_button.clicked.connect(self.cancel)
        self.experiments.currentRowChanged.connect(self._experiment_selected)
        state.project_changed.connect(self.refresh)
        state.models_changed.connect(self.refresh)
        state.experiments_changed.connect(self.refresh)
        state.runs_changed.connect(self._refresh_experiments)
        self._set_running(False)
        self.refresh()

    # -------------------------------------------------------------------------------
    def _sync_solver(self) -> None:
        rep = Representation(self.representation.currentData())
        kind = DEFAULT_SOLVER[rep]
        self.solver_kind.setCurrentIndex(self.solver_kind.findData(kind.value))
        if rep is Representation.CELL_POPULATION and self.time_unit.currentText() == "s":
            self.time_unit.setCurrentText("h")
        if rep is Representation.UNIT_POPULATION and self.time_unit.currentText() in ("s", "min"):
            self.time_unit.setCurrentText("day")
        self.coupling.setEnabled(rep is Representation.CELL_POPULATION)

    def _sync_representation(self) -> None:
        """Cell-population models default to the agent-based representation."""
        data = self.model_box.currentData()
        if data is None or self.state.project is None:
            return
        try:
            model = self.state.project.load_model(*data)
        except Exception:
            return
        suggested = suggested_representation(model)
        populations = (Representation.CELL_POPULATION, Representation.UNIT_POPULATION)
        current = Representation(self.representation.currentData())
        if suggested is not current and (suggested in populations or current in populations):
            self.representation.setCurrentIndex(self.representation.findData(suggested.value))

    def refresh(self) -> None:
        self.model_box.clear()
        for label, model_id, version in self.state.model_choices():
            self.model_box.addItem(label, (model_id, version))
        self._refresh_experiments()

    def _refresh_experiments(self) -> None:
        current = self.selected_experiment_id()
        self.experiments.clear()
        project = self.state.project
        if project is None:
            return
        for e in project.list_experiments():
            missing = len(project.missing_runs(e["id"]))
            item_text = f"{e['name']}  —  {'complete' if not missing else f'{missing} runs to go'}"
            self.experiments.addItem(item_text)
            self.experiments.item(self.experiments.count() - 1).setData(
                Qt.ItemDataRole.UserRole, e["id"]
            )
            if e["id"] == current:
                self.experiments.setCurrentRow(self.experiments.count() - 1)

    def selected_experiment_id(self) -> str | None:
        item = self.experiments.currentItem()
        return None if item is None else str(item.data(Qt.ItemDataRole.UserRole))

    def _experiment_selected(self) -> None:
        exp_id = self.selected_experiment_id()
        if exp_id is None or self.state.project is None:
            return
        d = self.state.project.load_experiment(exp_id)
        lines = [
            f"Hypothesis: {d.hypothesis or '—'}",
            f"Model {d.model_id} v{d.model_version} ({d.representation.value})",
            f"Solver: {d.solver.kind.value}, t_end={d.solver.t_end:g} {d.solver.time_unit}",
            f"Replicates: {d.replicates}, base seed {d.base_seed}",
            "Conditions:",
        ]
        for c in d.conditions:
            mods = [f"{k}={q}" for k, q in {**c.parameter_overrides, **c.initial_overrides}.items()]
            mods += [i.describe() for i in c.interventions]
            lines.append(f"  • {c.name}: {', '.join(mods) or 'model as saved'}")
        if d.parent_experiment_id:
            lines.append(
                f"Branched from {d.parent_experiment_id}: {'; '.join(d.changes_from_parent)}"
            )
        self.state.inspect("text", title=d.name, text="\n".join(lines))

    def create_experiment(self) -> ExperimentDefinition | None:
        project = self.state.project
        data = self.model_box.currentData()
        if project is None or data is None:
            QMessageBox.information(
                self, "VITALIS", "Open a project with at least one saved model."
            )
            return None
        try:
            model = project.load_model(*data)
            definition = ExperimentDefinition.for_model(
                model,
                name=self.name.text().strip() or "Experiment",
                hypothesis=self.hypothesis.text().strip() or None,
                representation=Representation(self.representation.currentData()),
                solver=SolverConfiguration(
                    kind=SolverKind(self.solver_kind.currentData()),
                    t_end=self.t_end.value(),
                    observation_interval=self.interval.value(),
                    time_unit=self.time_unit.currentText(),
                    coupling_step=(
                        self.coupling.value()
                        if self.coupling.value() > 0
                        and SolverKind(self.solver_kind.currentData()) is SolverKind.AGENT_BASED
                        else None
                    ),
                ),
                treatments=parse_conditions(self.treatments.toPlainText()),
                replicates=self.replicates.value(),
                base_seed=self.seed.value(),
            )
            project.save_experiment(definition)
        except Exception as exc:
            QMessageBox.warning(self, "Cannot create experiment", str(exc))
            return None
        self.state.experiments_changed.emit()
        self.state.status_message.emit(f"Created experiment '{definition.name}'")
        for row in range(self.experiments.count()):
            if self.experiments.item(row).data(Qt.ItemDataRole.UserRole) == str(definition.id):
                self.experiments.setCurrentRow(row)
        return definition

    # -- execution ----------------------------------------------------------------------
    def _set_running(self, running: bool) -> None:
        self.run_button.setEnabled(not running)
        self.pause_button.setEnabled(running)
        self.cancel_button.setEnabled(running)
        self.create_button.setEnabled(not running)

    def run_selected(self) -> None:
        exp_id = self.selected_experiment_id()
        project = self.state.project
        if exp_id is None or project is None:
            QMessageBox.information(self, "VITALIS", "Select an experiment to run.")
            return
        if not project.missing_runs(exp_id):
            QMessageBox.information(
                self, "VITALIS", "Every planned run of this experiment is recorded."
            )
            return
        self.worker = ExperimentWorker(project.root, exp_id, checkpoint_every=50)
        self.worker.start()
        self.started_at = time.monotonic()
        self.paused = False
        self.pause_button.setText("Pause")
        self.overall.setValue(0)
        self.current.setValue(0)
        self.log.appendPlainText(f"▶ started worker for experiment {exp_id[:8]}")
        self._set_running(True)
        self.timer.start()

    def toggle_pause(self) -> None:
        if self.worker is None:
            return
        if self.paused:
            self.worker.resume()
        else:
            self.worker.pause()
        self.paused = not self.paused
        self.pause_button.setText("Resume" if self.paused else "Pause")

    def cancel(self) -> None:
        if self.worker is not None:
            self.worker.cancel()
            self.log.appendPlainText("■ cancel requested (progress is checkpointed)")

    def _poll(self) -> None:
        if self.worker is None:
            self.timer.stop()
            return
        for event in self.worker.poll():
            self._handle(event)
        elapsed = time.monotonic() - self.started_at
        self.metrics.setText(f"{'Paused' if self.paused else 'Running'} — elapsed {elapsed:.1f} s")
        if self.worker.finished is not None:
            self.timer.stop()
            self.worker = None
            self._set_running(False)
            self.state.runs_changed.emit()

    def _handle(self, event: WorkerEvent) -> None:
        d = event.data
        if event.kind == "progress":
            self.overall.setValue(int(100 * d["overall"]))
            self.current.setValue(int(100 * d["run_fraction"]))
        elif event.kind == "run_started":
            resumed = (
                f" (resuming at t={d['resumed_from_s']:g} s)" if d.get("resumed_from_s") else ""
            )
            self.log.appendPlainText(
                f"  run {d['index'] + 1}/{d['total']}: {d['condition']} #{d['replicate']}{resumed}"
            )
        elif event.kind == "run_finished":
            self.log.appendPlainText(f"    ✓ {d['status']} (run {d['run_id'][:8]})")
            self.state.runs_changed.emit()
        elif event.kind == "checkpoint":
            self.log.appendPlainText(f"    checkpoint at t={d['time_s']:g} s")
        elif event.kind in ("paused", "resumed", "run_cancelled"):
            self.log.appendPlainText(f"  {event.kind.replace('_', ' ')}")
        elif event.kind == "error":
            self.log.appendPlainText(f"✗ error: {d['message']}")
        elif event.kind == "finished":
            self.metrics.setText(f"Finished: {d['status']}, {d['recorded_runs']} run(s) recorded")
            self.log.appendPlainText(f"■ {d['status']}: {d['recorded_runs']} run(s) recorded")

    def shutdown(self) -> None:
        if self.worker is not None:
            self.worker.cancel()
            try:
                self.worker.wait(timeout=10)
            except TimeoutError:
                self.worker.terminate()
