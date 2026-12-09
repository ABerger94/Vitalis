"""Discover: compare conditions over replicates and trace every curve back to its model.

Selecting a curve opens the inspector on the entity behind the plotted variable, the
mechanisms acting on it, the condition's overrides and the provenance of its runs.
"""

from __future__ import annotations

import multiprocessing
from concurrent.futures import Future, ProcessPoolExecutor
from typing import Any

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSlider,
    QSplitter,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from vitalis.application.experiments import RunOutcome
from vitalis.discovery.comparisons import compare_conditions, mean_trajectory
from vitalis.discovery.sensitivity import SensitivityReport, sensitivity_for_experiment
from vitalis.ui.state import AppState
from vitalis.ui.widgets import fill_table, heading, make_table, selected_payload

# Okabe-Ito palette (colour-blind safe)
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]


class DiscoverWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        self.outcomes: list[RunOutcome] = []
        self.curves: dict[str, Any] = {}
        self._cell_times = np.zeros(0)
        self._pool: ProcessPoolExecutor | None = None
        self._future: Future[SensitivityReport] | None = None
        self._timer = QTimer(self)
        self._timer.setInterval(150)
        self._timer.timeout.connect(self._check_sensitivity)

        pg.setConfigOptions(antialias=True, background="w", foreground="k")
        layout = QVBoxLayout(self)
        layout.addWidget(heading("Discover"))
        bar = QHBoxLayout()
        self.experiment_box = QComboBox()
        self.variable_box = QComboBox()
        self.replicates = QCheckBox("show replicates")
        for w in (
            QLabel("Experiment"),
            self.experiment_box,
            QLabel("Variable"),
            self.variable_box,
            self.replicates,
        ):
            bar.addWidget(w)
        bar.addStretch(1)
        layout.addLayout(bar)

        split = QSplitter(Qt.Orientation.Vertical)
        self.plot = pg.PlotWidget()
        self.plot.showGrid(x=True, y=True, alpha=0.2)
        self.legend = self.plot.addLegend(offset=(-10, 10))
        split.addWidget(self.plot)

        tabs = QTabWidget()
        compare = QWidget()
        cl = QVBoxLayout(compare)
        row = QHBoxLayout()
        self.observable = QLineEdit()
        self.observable.setPlaceholderText("final:P, auc:S, max:ES, time_to(0.5):P")
        self.compare_button = QPushButton("Compare conditions")
        row.addWidget(QLabel("Observable"))
        row.addWidget(self.observable, 1)
        row.addWidget(self.compare_button)
        cl.addLayout(row)
        self.comparison = make_table(
            ["Condition", "n", "Mean", "95% CI", "Δ vs control", "Relative", "p (Welch)"]
        )
        cl.addWidget(self.comparison)
        tabs.addTab(compare, "Comparison")

        sens = QWidget()
        sl = QVBoxLayout(sens)
        srow = QHBoxLayout()
        self.sens_button = QPushButton("Local sensitivity of the observable (control condition)")
        self.sens_status = QLabel()
        srow.addWidget(self.sens_button)
        srow.addWidget(self.sens_status, 1)
        sl.addLayout(srow)
        self.sensitivity = make_table(
            ["Parameter", "Value", "Normalized d ln Y / d ln p", "± SE", "dY/dp"]
        )
        sl.addWidget(self.sensitivity)
        tabs.addTab(sens, "Sensitivity")

        self.runs = make_table(["Run", "Condition", "Rep", "Seed", "Status", "Events"])
        tabs.addTab(self.runs, "Runs")

        cells = QWidget()
        cells_layout = QVBoxLayout(cells)
        crow = QHBoxLayout()
        self.cell_variable = QComboBox()
        self.cell_time = QSlider(Qt.Orientation.Horizontal)
        self.cell_time_label = QLabel()
        crow.addWidget(QLabel("Cell variable"))
        crow.addWidget(self.cell_variable)
        crow.addWidget(QLabel("Time"))
        crow.addWidget(self.cell_time, 1)
        crow.addWidget(self.cell_time_label)
        cells_layout.addLayout(crow)
        self.cell_plot = pg.PlotWidget()
        self.cell_plot.showGrid(x=True, y=True, alpha=0.2)
        self.cell_legend = self.cell_plot.addLegend(offset=(10, 10))
        cells_layout.addWidget(self.cell_plot, 1)
        self.lineage_summary = QLabel()
        self.lineage_summary.setWordWrap(True)
        cells_layout.addWidget(self.lineage_summary)
        self.cells_tab_index = tabs.addTab(cells, "Cells")
        self.detail_tabs = tabs
        split.addWidget(tabs)
        split.setSizes([460, 260])
        layout.addWidget(split)

        self.experiment_box.currentIndexChanged.connect(self.load_experiment)
        self.variable_box.currentIndexChanged.connect(self.redraw)
        self.replicates.toggled.connect(self.redraw)
        self.compare_button.clicked.connect(self.compare)
        self.sens_button.clicked.connect(self.start_sensitivity)
        self.runs.itemSelectionChanged.connect(self._inspect_run)
        self.cell_variable.currentIndexChanged.connect(self.redraw_cells)
        self.cell_time.valueChanged.connect(self.redraw_cells)
        state.project_changed.connect(self.refresh)
        state.experiments_changed.connect(self.refresh)
        state.runs_changed.connect(self.refresh)
        self.refresh()

    # -------------------------------------------------------------------------------
    def refresh(self) -> None:
        current = self.experiment_box.currentData()
        self.experiment_box.blockSignals(True)
        self.experiment_box.clear()
        if self.state.project is not None:
            for e in self.state.project.list_experiments():
                self.experiment_box.addItem(e["name"], e["id"])
        idx = self.experiment_box.findData(current) if current else -1
        self.experiment_box.setCurrentIndex(idx if idx >= 0 else self.experiment_box.count() - 1)
        self.experiment_box.blockSignals(False)
        self.load_experiment()

    def load_experiment(self) -> None:
        project, exp_id = self.state.project, self.experiment_box.currentData()
        self.outcomes = []
        if project is not None and exp_id is not None:
            for record in project.list_runs(exp_id):
                if record.status == "completed":
                    self.outcomes.append(
                        RunOutcome(record=record, result=project.load_result(record.id))
                    )
        variables = [v.name for v in self.outcomes[0].result.variables] if self.outcomes else []
        current = self.variable_box.currentText()
        self.variable_box.blockSignals(True)
        self.variable_box.clear()
        self.variable_box.addItems(variables)
        if current in variables:
            self.variable_box.setCurrentText(current)
        self.variable_box.blockSignals(False)
        fill_table(
            self.runs,
            [
                (
                    str(o.record.id)[:8],
                    o.record.condition,
                    o.record.replicate,
                    o.record.seed,
                    o.record.status,
                    "; ".join(o.record.events),
                )
                for o in self.outcomes
            ],
            payloads=[o.record for o in self.outcomes],
        )
        if variables and not self.observable.text():
            self.observable.setText(f"final:{variables[-1]}")
        self._load_cells()
        self.redraw()

    # -- per-cell data (cell-population runs) ---------------------------------------
    def _cell_runs(self) -> dict[str, RunOutcome]:
        """The first replicate of each condition that carries per-cell data."""
        out: dict[str, RunOutcome] = {}
        for condition, runs in self.conditions().items():
            for o in runs:
                if o.result.agents is not None:
                    out[condition] = o
                    break
        return out

    def _load_cells(self) -> None:
        runs = self._cell_runs()
        names: list[str] = []
        times = np.zeros(0)
        if runs:
            first = next(iter(runs.values())).result
            assert first.agents is not None
            names = [k for k in first.agents.snapshots if k not in ("time", "cell_id")]
            times = first.times
        current = self.cell_variable.currentText()
        self.cell_variable.blockSignals(True)
        self.cell_variable.clear()
        self.cell_variable.addItems(names)
        if current in names:
            self.cell_variable.setCurrentText(current)
        self.cell_variable.blockSignals(False)
        self._cell_times = times
        self.cell_time.blockSignals(True)
        self.cell_time.setRange(0, max(0, len(times) - 1))
        self.cell_time.setValue(max(0, len(times) - 1) // 2)
        self.cell_time.blockSignals(False)
        self.redraw_cells()

    def redraw_cells(self) -> None:
        self.cell_plot.clear()
        self.cell_legend.clear()
        runs = self._cell_runs()
        variable = self.cell_variable.currentText()
        if not runs or not variable or not len(self._cell_times):
            self.cell_plot.setTitle("Per-cell data exists for cell-population runs only")
            self.lineage_summary.setText("")
            return
        t = float(self._cell_times[min(self.cell_time.value(), len(self._cell_times) - 1)])
        unit = next(iter(runs.values())).result.time_unit
        first_agents = next(iter(runs.values())).result.agents
        assert first_agents is not None
        nearest = first_agents.nearest_snapshot_time(t)
        t = t if nearest is None else nearest  # runs may keep snapshots for a subset
        self.cell_time_label.setText(f"{t:g} {unit}")
        snapshots = {
            c: o.result.agents.cells_at(t)[variable]  # type: ignore[union-attr]
            for c, o in runs.items()
        }
        values = np.concatenate([v for v in snapshots.values() if v.size] or [np.zeros(0)])
        self.cell_plot.setTitle(f"Distribution of {variable} over living cells at {t:g} {unit}")
        first = next(iter(runs.values())).result
        units = {v.name: v.unit for v in first.variables}
        unit_text = units.get(f"{variable} (mean)")
        self.cell_plot.setLabel("bottom", f"{variable} [{unit_text}]" if unit_text else variable)
        self.cell_plot.setLabel("left", "cells")
        if values.size:
            lo, hi = float(values.min()), float(values.max())
            edges = np.linspace(lo, hi if hi > lo else lo + 1.0, 31)
            for i, (condition, v) in enumerate(snapshots.items()):
                counts, _ = np.histogram(v, bins=edges)
                self.cell_plot.plot(
                    edges,
                    counts,
                    stepMode="center",
                    pen=pg.mkPen(PALETTE[i % len(PALETTE)], width=2),
                    name=f"{condition} ({v.size} cells)",
                )
        lines = []
        for condition, o in runs.items():
            lineage = o.result.agents.lineage  # type: ignore[union-attr]
            fate = lineage["fate"]
            gens = lineage["generation"]
            causes = {str(c) for c in lineage["cause"] if c}
            lines.append(
                f"<b>{condition}</b>: {fate.size} cells ever lived, "
                f"{int(np.sum(fate == 'divided'))} divided, {int(np.sum(fate == 'died'))} died"
                + (f" ({', '.join(sorted(causes))})" if causes else "")
                + f", up to generation {int(gens.max()) if gens.size else 0}"
            )
        self.lineage_summary.setText("<br>".join(lines))

    def conditions(self) -> dict[str, list[RunOutcome]]:
        grouped: dict[str, list[RunOutcome]] = {}
        for o in self.outcomes:
            grouped.setdefault(o.record.condition, []).append(o)
        return grouped

    def redraw(self) -> None:
        self.plot.clear()
        self.legend.clear()
        self.curves.clear()
        variable = self.variable_box.currentText()
        if not self.outcomes or not variable:
            self.plot.setTitle("No completed runs to display")
            return
        first = self.outcomes[0].result
        self.plot.setTitle(f"{variable} — mean ± SD over replicates")
        self.plot.setLabel("left", f"{variable} [{first.unit_of(variable)}]")
        self.plot.setLabel("bottom", f"time [{first.time_unit}]")
        for i, (condition, runs) in enumerate(self.conditions().items()):
            color = PALETTE[i % len(PALETTE)]
            results = [o.result for o in runs]
            try:
                t, mean, sd = mean_trajectory(results, variable)
            except ValueError:
                continue
            if self.replicates.isChecked():
                for r in results:
                    self.plot.plot(
                        r.times, r.series(variable), pen=pg.mkPen(color, width=1, alpha=60)
                    )
            if len(results) > 1:
                upper = pg.PlotDataItem(t, mean + sd, pen=pg.mkPen(None))
                lower = pg.PlotDataItem(t, mean - sd, pen=pg.mkPen(None))
                band = pg.FillBetweenItem(
                    upper,
                    lower,
                    brush=pg.mkBrush(
                        pg.mkColor(color).red(),
                        pg.mkColor(color).green(),
                        pg.mkColor(color).blue(),
                        50,
                    ),
                )
                self.plot.addItem(band)
            curve = self.plot.plot(
                t, mean, pen=pg.mkPen(color, width=2.5), name=f"{condition} (n={len(results)})"
            )
            curve.curve.setClickable(True, width=8)
            curve.sigClicked.connect(lambda _item, c=condition: self.inspect_curve(c))
            self.curves[condition] = curve

    def inspect_curve(self, condition: str) -> None:
        """Show the model state, mechanisms and provenance behind a plotted series."""
        project = self.state.project
        runs = self.conditions().get(condition, [])
        variable = self.variable_box.currentText()
        if project is None or not runs:
            return
        record = runs[0].record
        model = project.load_model(record.model_id, record.model_version)
        result = runs[0].result
        var = result.variables[result.column_index(variable)]
        self.state.inspect(
            "variable",
            model=model,
            entity_id=var.entity_id,
            variable=variable,
            condition=condition,
            unit=var.unit,
            n_runs=len(runs),
            records=[o.record for o in runs],
        )

    def compare(self) -> None:
        if not self.outcomes:
            return
        try:
            comparison = compare_conditions(self.outcomes, self.observable.text().strip())
        except Exception as exc:
            self.state.status_message.emit(f"Comparison failed: {exc}")
            return

        def fmt(v: float | None, spec: str = ".4g") -> str:
            return "" if v is None or (isinstance(v, float) and np.isnan(v)) else format(v, spec)

        fill_table(
            self.comparison,
            [
                (
                    c.condition,
                    c.n,
                    fmt(c.mean),
                    f"[{fmt(c.ci95_low)}, {fmt(c.ci95_high)}]",
                    fmt(c.difference_vs_control, "+.4g"),
                    "" if c.relative_change is None else f"{100 * c.relative_change:+.1f}%",
                    fmt(c.p_value, ".3g"),
                )
                for c in comparison.conditions
            ],
        )
        self.state.status_message.emit(f"Compared {comparison.observable} [{comparison.unit}]")

    # -- sensitivity in a worker process ----------------------------------------------
    def start_sensitivity(self) -> None:
        project, exp_id = self.state.project, self.experiment_box.currentData()
        if project is None or exp_id is None or self._future is not None:
            return
        if self._pool is None:
            self._pool = ProcessPoolExecutor(
                max_workers=1, mp_context=multiprocessing.get_context("spawn")
            )
        self._future = self._pool.submit(
            sensitivity_for_experiment, str(project.root), exp_id, [self.observable.text().strip()]
        )
        self.sens_status.setText("computing in a worker process…")
        self.sens_button.setEnabled(False)
        self._timer.start()

    def _check_sensitivity(self) -> None:
        if self._future is None or not self._future.done():
            return
        self._timer.stop()
        self.sens_button.setEnabled(True)
        future, self._future = self._future, None
        try:
            report = future.result()
        except Exception as exc:
            self.sens_status.setText(f"failed: {exc}")
            return
        obs = report.observables[0]
        rows = report.ranked(obs)
        fill_table(
            self.sensitivity,
            [
                (
                    e.parameter,
                    f"{e.value:g} {e.unit}",
                    f"{e.normalized:+.4f}",
                    "" if e.normalized_se is None else f"{e.normalized_se:.4f}",
                    f"{e.absolute:+.4g}",
                )
                for e in rows
            ],
        )
        self.sens_status.setText(
            f"{obs}: baseline {rows[0].baseline:.4g} ({'; '.join(report.notes)})"
            if rows
            else "no parameters"
        )

    def wait_for_sensitivity(self, timeout: float = 60) -> None:
        """Test helper: block until the sensitivity job completes."""
        if self._future is not None:
            self._future.result(timeout=timeout)
            self._check_sensitivity()

    def _inspect_run(self) -> None:
        record = selected_payload(self.runs)
        if record is not None:
            self.state.inspect("run", record=record)

    def shutdown(self) -> None:
        if self._pool is not None:
            self._pool.shutdown(wait=False, cancel_futures=True)
