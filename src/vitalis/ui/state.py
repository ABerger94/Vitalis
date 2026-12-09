"""Application state shared by all workspaces, with Qt change notifications."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from PySide6.QtCore import QObject, Signal

from vitalis.application.projects import Project
from vitalis.domain.model import ModelDefinition


@dataclass(frozen=True)
class InspectTarget:
    """What the inspector should show. ``kind`` is one of: entity, relationship, binding,
    contract, variable, run, evidence, model, issue."""

    kind: str
    payload: dict[str, Any]


class AppState(QObject):
    project_changed = Signal()
    models_changed = Signal()
    experiments_changed = Signal()
    runs_changed = Signal()
    inspect_requested = Signal(object)  # InspectTarget
    status_message = Signal(str)

    def __init__(self) -> None:
        super().__init__()
        self.project: Project | None = None

    # -- project lifecycle -----------------------------------------------------------
    def open_project(self, path: Path | str) -> None:
        self.close_project()
        self.project = Project.open(path)
        self.project_changed.emit()
        self.status_message.emit(f"Opened project '{self.project.name}'")

    def create_project(self, path: Path | str, name: str) -> None:
        self.close_project()
        self.project = Project.create(path, name)
        self.project_changed.emit()
        self.status_message.emit(f"Created project '{name}'")

    def close_project(self) -> None:
        if self.project is not None:
            self.project.close()
            self.project = None
            self.project_changed.emit()

    # -- helpers ---------------------------------------------------------------------
    def model_choices(self) -> list[tuple[str, str, int]]:
        """(label, model id, latest version) for every model in the project."""
        if self.project is None:
            return []
        latest: dict[str, dict[str, Any]] = {}
        for row in self.project.list_models():
            if row["id"] not in latest or row["version"] > latest[row["id"]]["version"]:
                latest[row["id"]] = row
        return [
            (f"{r['name']} (v{r['version']})", r["id"], int(r["version"]))
            for r in sorted(latest.values(), key=lambda r: r["name"])
        ]

    def load_model(self, model_id: str, version: int | None = None) -> ModelDefinition:
        assert self.project is not None
        return self.project.load_model(model_id, version)

    def inspect(self, kind: str, **payload: Any) -> None:
        self.inspect_requested.emit(InspectTarget(kind, payload))
