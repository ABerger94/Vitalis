"""Overview: project summary, models, experiments, recent runs, active simulations."""

from __future__ import annotations

from collections import Counter

from PySide6.QtWidgets import QGridLayout, QGroupBox, QLabel, QVBoxLayout, QWidget

from vitalis.ui.state import AppState
from vitalis.ui.widgets import fill_table, heading, make_table, selected_payload


class OverviewWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        layout = QVBoxLayout(self)
        layout.addWidget(heading("Overview"))
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.activity = QLabel("No active simulations.")
        layout.addWidget(self.activity)

        grid = QGridLayout()
        self.models = make_table(["Model", "Version", "Content hash"])
        self.experiments = make_table(["Experiment", "Model", "Runs", "Parent"])
        self.runs = make_table(["Run", "Experiment", "Condition", "Rep", "Status", "Finished"])
        for i, (title, table) in enumerate(
            [("Models", self.models), ("Experiments", self.experiments)]
        ):
            box = QGroupBox(title)
            QVBoxLayout(box).addWidget(table)
            grid.addWidget(box, 0, i)
        box = QGroupBox("Recent runs")
        QVBoxLayout(box).addWidget(self.runs)
        grid.addWidget(box, 1, 0, 1, 2)
        layout.addLayout(grid)
        self.runs.itemSelectionChanged.connect(self._inspect_run)

        for signal in (
            state.project_changed,
            state.models_changed,
            state.experiments_changed,
            state.runs_changed,
        ):
            signal.connect(self.refresh)
        self.refresh()

    def set_activity(self, text: str) -> None:
        self.activity.setText(text)

    def refresh(self) -> None:
        project = self.state.project
        if project is None:
            self.summary.setText("<i>No project open. Use File → New project or Open project.</i>")
            for t in (self.models, self.experiments, self.runs):
                fill_table(t, [])
            return
        models = project.list_models()
        experiments = project.list_experiments()
        runs = project.list_runs()
        statuses = Counter(r.status for r in runs)
        self.summary.setText(
            f"<b>{project.name}</b> — {project.root}<br>"
            f"{len({m['id'] for m in models})} models ({len(models)} versions), "
            f"{len(experiments)} experiments, {len(runs)} runs "
            f"({', '.join(f'{v} {k}' for k, v in sorted(statuses.items())) or 'none'})"
        )
        fill_table(self.models, [(m["name"], m["version"], m["content_hash"][:12]) for m in models])
        names = {e["id"]: e["name"] for e in experiments}
        counts = Counter(str(r.experiment_id) for r in runs)
        model_names = {m["id"]: m["name"] for m in models}
        fill_table(
            self.experiments,
            [
                (
                    e["name"],
                    f"{model_names.get(e['model_id'], '?')} v{e['model_version']}",
                    counts.get(e["id"], 0),
                    names.get(e["parent_id"], "") if e["parent_id"] else "",
                )
                for e in experiments
            ],
        )
        recent = sorted(runs, key=lambda r: r.finished_at, reverse=True)[:50]
        fill_table(
            self.runs,
            [
                (
                    str(r.id)[:8],
                    names.get(str(r.experiment_id), "?"),
                    r.condition,
                    r.replicate,
                    r.status,
                    r.finished_at.strftime("%Y-%m-%d %H:%M:%S"),
                )
                for r in recent
            ],
            payloads=recent,
        )

    def _inspect_run(self) -> None:
        record = selected_payload(self.runs)
        if record is not None:
            self.state.inspect("run", record=record)
