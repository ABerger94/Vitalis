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

from vitalis.application.experiments import ExperimentDefinition, RunOutcome, RunRecord
from vitalis.discovery.comparisons import compare_conditions, mean_trajectory
from vitalis.discovery.sensitivity import SensitivityReport, sensitivity_for_experiment
from vitalis.discovery.sweeps import (
    SweepGrid,
    make_sweep,
    parse_axis,
    sweep_grid,
    value_labels,
)
from vitalis.domain.review import ReviewLevel
from vitalis.simulation.results import SimulationResult
from vitalis.ui.state import AppState
from vitalis.ui.widgets import fill_table, heading, make_table, selected_payload

#: Above this many conditions only the control and the selected sweep point are plotted.
MAX_PLOTTED_CONDITIONS = 12

# Okabe-Ito palette (colour-blind safe)
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]


def review_banner(records: list[RunRecord]) -> str:
    """One line stating the review state the shown runs were computed with: the lowest
    level among them, and every speculative component they used."""
    if not records:
        return ""
    reviews = [r.review for r in records]
    known = [r for r in reviews if r is not None]
    if not known:
        return "<span style='color:#8a6d00'>Review state not recorded for these runs.</span>"
    lowest = min(known, key=lambda r: r.level.rank)
    speculative = sorted({c for r in known for c in r.speculative})
    text = lowest.release_label.capitalize()
    if len(known) < len(reviews):
        text += " (some runs have no recorded review state)"
    if speculative:
        text += ": speculative components: " + ", ".join(speculative)
    color = "#1b5e20" if lowest.release_label == "scientifically reviewed" else "#8a6d00"
    if lowest.level is ReviewLevel.UNREVIEWED:
        color = "#b00020"
    return f"<span style='color:{color}'>{text}</span>"


class DiscoverWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        self.outcomes: list[RunOutcome] = []
        self.definition: ExperimentDefinition | None = None
        self.grid: SweepGrid | None = None
        self.selected_point: str | None = None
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
        #: Review state of the runs shown; results of unreviewed models say so up front.
        self.review_banner = QLabel()
        self.review_banner.setWordWrap(True)
        layout.addWidget(self.review_banner)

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
        self.sweep_tab_index = tabs.addTab(self._build_sweep_tab(), "Sweep")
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
        self.sweep_create.clicked.connect(self.create_sweep)
        self.sweep_map_button.clicked.connect(self.draw_sweep)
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
        self.selected_point = None
        self.definition = (
            project.load_experiment(exp_id) if project is not None and exp_id is not None else None
        )
        if project is not None and exp_id is not None:
            for record in project.list_runs(exp_id):
                if record.status == "completed":
                    self.outcomes.append(
                        RunOutcome(record=record, result=project.load_result(record.id))
                    )
        self.review_banner.setText(review_banner([o.record for o in self.outcomes]))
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
        self.draw_sweep()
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
            names = [k for k in first.agents.snapshots if k not in ("time", "cell_id", "unit_id")]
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
        first = next(iter(runs.values())).result
        if any(v.dtype == object for v in snapshots.values()):
            self._draw_categories(snapshots, variable, t, unit, first)
            return
        values = np.concatenate([v for v in snapshots.values() if v.size] or [np.zeros(0)])
        self.cell_plot.setTitle(f"Distribution of {variable} over living cells at {t:g} {unit}")
        units = {v.name: v.unit for v in first.variables}
        unit_text = units.get(f"{variable} (mean)")
        self.cell_plot.setLabel("bottom", f"{variable} [{unit_text}]" if unit_text else variable)
        is_units = "unit_population" in first.metadata
        self.cell_plot.setLabel("left", "units" if is_units else "cells")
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
                    name=f"{condition} ({v.size} {'units' if is_units else 'cells'})",
                )
        if is_units:
            self.lineage_summary.setText(self._unit_summary(runs))
            return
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

    def _draw_categories(
        self,
        snapshots: dict[str, np.ndarray],
        variable: str,
        t: float,
        unit: str,
        first: SimulationResult,
    ) -> None:
        """Share of units in each named state (unit populations)."""
        states = list(first.metadata.get("unit_population", {}).get("states", []))
        for v in snapshots.values():
            states += [str(x) for x in v if str(x) not in states]
        self.cell_plot.setTitle(f"Share of units in each {variable} at {t:g} {unit}")
        self.cell_plot.setLabel("bottom", f"{variable} ({', '.join(states)})")
        self.cell_plot.setLabel("left", "fraction of units")
        n = max(1, len(snapshots))
        width = 0.8 / n
        lines = []
        for i, (condition, v) in enumerate(snapshots.items()):
            shares = np.array(
                [float(np.mean(v == s)) if v.size else 0.0 for s in states], dtype=float
            )
            x = np.arange(len(states)) - 0.4 + width * (i + 0.5)
            self.cell_plot.addItem(
                pg.BarGraphItem(x=x, height=shares, width=width, brush=PALETTE[i % len(PALETTE)])
            )
            lines.append(
                f"<b>{condition}</b>: "
                + ", ".join(f"{s} {f:.1%}" for s, f in zip(states, shares, strict=True))
            )
        self.lineage_summary.setText("<br>".join(lines))

    @staticmethod
    def _unit_summary(runs: dict[str, RunOutcome]) -> str:
        lines = []
        for condition, o in runs.items():
            sojourns = o.result.agents.lineage  # type: ignore[union-attr]
            n = int(sojourns["unit_id"].size) if "unit_id" in sojourns else 0
            lines.append(
                f"<b>{condition}</b>: {n} sojourns recorded"
                if n
                else f"<b>{condition}</b>: sojourns not recorded (enable record_sojourns)"
            )
        return "<br>".join(lines)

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
        grouped = self.conditions()
        if len(grouped) > MAX_PLOTTED_CONDITIONS and self.definition is not None:
            keep = {self.definition.control.name, self.selected_point}
            grouped = {c: runs for c, runs in grouped.items() if c in keep}
            self.plot.setTitle(
                f"{variable} — control and the selected sweep point "
                f"({len(self.conditions())} conditions; pick one on the Sweep map)"
            )
        for i, (condition, runs) in enumerate(grouped.items()):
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

    # -- two-parameter sweeps ----------------------------------------------------------
    def _build_sweep_tab(self) -> QWidget:
        tab = QWidget()
        layout = QVBoxLayout(tab)
        create = QHBoxLayout()
        self.sweep_name = QLineEdit()
        self.sweep_name.setPlaceholderText("sweep name")
        self.sweep_axis1 = QLineEdit()
        self.sweep_axis1.setPlaceholderText("catalysis.k=1:20:5:log 1/s")
        self.sweep_axis2 = QLineEdit()
        self.sweep_axis2.setPlaceholderText("S=10,50,100 uM (optional)")
        self.sweep_create = QPushButton("Create sweep from this experiment")
        for w in (
            QLabel("Axis 1"),
            self.sweep_axis1,
            QLabel("Axis 2"),
            self.sweep_axis2,
            QLabel("Name"),
            self.sweep_name,
            self.sweep_create,
        ):
            create.addWidget(w, 1 if isinstance(w, QLineEdit) else 0)
        layout.addLayout(create)
        show = QHBoxLayout()
        self.sweep_observable = QLineEdit()
        self.sweep_observable.setPlaceholderText("final:P, auc:S, time_to(0.5):P")
        self.sweep_map_button = QPushButton("Map observable")
        self.sweep_status = QLabel()
        self.sweep_status.setWordWrap(True)
        show.addWidget(QLabel("Observable"))
        show.addWidget(self.sweep_observable, 1)
        show.addWidget(self.sweep_map_button)
        show.addWidget(self.sweep_status, 2)
        layout.addLayout(show)
        self.sweep_plot = pg.PlotWidget()
        self.sweep_plot.setAspectLocked(False)
        self.sweep_image = pg.ImageItem(axisOrder="row-major")
        self.sweep_plot.addItem(self.sweep_image)
        self.sweep_colorbar = pg.ColorBarItem(
            colorMap=pg.colormap.get("viridis"), interactive=False, width=12
        )
        self.sweep_colorbar.setImageItem(self.sweep_image, insert_in=self.sweep_plot.getPlotItem())
        self.sweep_marker = pg.ScatterPlotItem(
            size=14, symbol="s", pen=pg.mkPen("#D55E00", width=2.5), brush=pg.mkBrush(None)
        )
        self.sweep_plot.addItem(self.sweep_marker)
        # grid points whose mean rests on fewer than all planned replicates
        self.sweep_incomplete = pg.ScatterPlotItem(
            size=9, symbol="x", pen=pg.mkPen("#555555", width=1.5), brush=pg.mkBrush("#555555")
        )
        self.sweep_plot.addItem(self.sweep_incomplete)
        self.sweep_image.mouseClickEvent = self._sweep_clicked
        layout.addWidget(self.sweep_plot, 1)
        return tab

    def create_sweep(self) -> ExperimentDefinition | None:
        """Branch the selected experiment into a sweep over one or two axes."""
        project, base = self.state.project, self.definition
        if project is None or base is None:
            return None
        try:
            axes = [parse_axis(t.text()) for t in (self.sweep_axis1, self.sweep_axis2) if t.text()]
            name = self.sweep_name.text().strip() or f"{base.name} sweep"
            model = project.load_model(base.model_id, base.model_version)
            sweep = make_sweep(base, name, axes, model=model, registry=project.registry)
        except ValueError as exc:
            self.sweep_status.setText(f"Cannot create the sweep: {exc}")
            return None
        project.save_experiment(sweep)
        self.state.experiments_changed.emit()
        self.state.status_message.emit(
            f"Created sweep '{sweep.name}' with {len(sweep.treatments)} grid points; "
            "run it from Simulate (identical runs are reused)"
        )
        return sweep

    def draw_sweep(self) -> None:
        project, definition = self.state.project, self.definition
        self.grid = None
        self.sweep_image.clear()
        self.sweep_marker.clear()
        self.sweep_incomplete.clear()
        if project is None or definition is None or not definition.sweep:
            self.sweep_status.setText(
                "This experiment is not a sweep. Describe one or two axes above to create one."
            )
            return
        spec = self.sweep_observable.text().strip() or self.observable.text().strip()
        if not spec:
            self.sweep_status.setText("Enter an observable to map.")
            return
        self.sweep_observable.setText(spec)
        try:
            grid = sweep_grid(project, definition.id, spec)
        except Exception as exc:
            self.sweep_status.setText(f"Cannot map {spec}: {exc}")
            return
        self.grid = grid
        mean = grid.mean if grid.mean.ndim == 2 else grid.mean.reshape(-1, 1)
        finite = mean[np.isfinite(mean)]
        if finite.size:
            image = np.where(np.isfinite(mean), mean, np.nan)
            self.sweep_image.setImage(image, autoLevels=False)
            lo, hi = float(finite.min()), float(finite.max())
            # differences at rounding level are not data: show such a grid as uniform
            # rather than stretching them across the whole colour map
            span = max(abs(lo), abs(hi), 1e-300)
            if hi - lo <= 1e-9 * span:
                lo, hi = lo - 0.5 * span, hi + 0.5 * span
            self.sweep_colorbar.setLevels((lo, hi))
        self.sweep_image.setRect(0, 0, mean.shape[1], mean.shape[0])
        short = (grid.n < grid.replicates).reshape(mean.shape)
        rows_idx, cols_idx = np.nonzero(short)
        self.sweep_incomplete.setData(cols_idx + 0.5, rows_idx + 0.5)
        rows = grid.axes[0]
        cols = grid.axes[1] if len(grid.axes) > 1 else None
        left, bottom = self.sweep_plot.getAxis("left"), self.sweep_plot.getAxis("bottom")
        left.setTicks([[(i + 0.5, label) for i, label in enumerate(value_labels(rows))]])
        left.setLabel(f"{rows.reference} [{rows.values[0].unit}]")
        if cols is not None:
            bottom.setTicks([[(j + 0.5, label) for j, label in enumerate(value_labels(cols))]])
            bottom.setLabel(f"{cols.reference} [{cols.values[0].unit}]")
        else:
            bottom.setTicks([[]])
            bottom.setLabel("")
        self.sweep_plot.setTitle(f"{grid.observable} [{grid.unit}] — mean over replicates")
        self.sweep_plot.autoRange()
        control = "" if not np.isfinite(grid.control_mean) else f"{grid.control_mean:.4g}"
        self.sweep_status.setText(
            f"{grid.mean.size} grid points"
            + (
                f"; range {float(finite.min()):.4g} to {float(finite.max()):.4g} {grid.unit}"
                if finite.size
                else ""
            )
            + (f"; control {control} {grid.unit}" if control else "")
            + ". Click a cell to inspect its runs."
            + (" An x marks points with fewer than all planned replicates." if short.any() else "")
            + "".join(f"\nNote: {note}." for note in grid.caveats())
        )
        if self.selected_point is not None:
            self._mark_point(self.selected_point)

    def _sweep_clicked(self, event: Any) -> None:
        pos = event.pos()
        self.select_sweep_point(int(pos.y()), int(pos.x()))
        event.accept()

    def select_sweep_point(self, row: int, col: int = 0) -> str | None:
        """Select a grid cell: plot its trajectories and open the inspector on them."""
        grid = self.grid
        if grid is None:
            return None
        names = grid.conditions if grid.conditions.ndim == 2 else grid.conditions.reshape(-1, 1)
        if not (0 <= row < names.shape[0] and 0 <= col < names.shape[1]):
            return None
        condition = str(names[row, col])
        self.selected_point = condition
        self._mark_point(condition)
        mean = grid.mean.reshape(names.shape)[row, col]
        se = grid.se.reshape(names.shape)[row, col]
        idx = np.unravel_index(row * names.shape[1] + col, grid.n.shape)
        n = int(grid.n[idx])
        value = "no defined values" if n == 0 else f"{mean:.4g} {grid.unit}"
        if n > 1:
            value += f" ± {se:.2g} (SE)"
        value += f"; n={n} of {grid.replicates} planned"
        for count, label in (
            (int(grid.n_undefined[idx]), "undefined"),
            (int(grid.n_failed[idx]), "failed"),
            (int(grid.n_missing[idx]), "not run"),
        ):
            if count:
                value += f", {count} {label}"
        self.sweep_status.setText(f"{condition}: {value}")
        self.redraw()
        if condition in self.curves:
            self.inspect_curve(condition)
        return condition

    def _mark_point(self, condition: str) -> None:
        grid = self.grid
        if grid is None:
            return
        names = grid.conditions if grid.conditions.ndim == 2 else grid.conditions.reshape(-1, 1)
        hits = np.argwhere(names == condition)
        if hits.size:
            r, c = hits[0]
            self.sweep_marker.setData([c + 0.5], [r + 0.5])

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
