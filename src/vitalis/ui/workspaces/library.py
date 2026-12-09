"""Library: mechanisms, model versions with diffs, experiment lineage, evidence."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QPlainTextEdit,
    QSplitter,
    QTabWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from vitalis.ui.state import AppState
from vitalis.ui.widgets import fill_table, heading, make_table, selected_payload


class LibraryWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        layout = QVBoxLayout(self)
        layout.addWidget(heading("Library"))
        self.tabs = QTabWidget()
        self.mechanisms = make_table(["Mechanism", "Key", "Version", "Category", "Representations"])
        self.tabs.addTab(self.mechanisms, "Mechanisms")

        models = QSplitter(Qt.Orientation.Horizontal)
        self.versions = make_table(["Model", "Version", "Content hash", "Saved"])
        self.version_diff = QPlainTextEdit()
        self.version_diff.setReadOnly(True)
        models.addWidget(self.versions)
        models.addWidget(self.version_diff)
        self.tabs.addTab(models, "Model versions")

        self.lineage = QTreeWidget()
        self.lineage.setHeaderLabels(["Experiment", "Model", "Changes from parent"])
        self.tabs.addTab(self.lineage, "Experiment lineage")

        self.evidence = make_table(["Evidence", "Type", "Source", "Model", "Limitations"])
        self.tabs.addTab(self.evidence, "Evidence")
        layout.addWidget(self.tabs)

        self.mechanisms.itemSelectionChanged.connect(self._inspect_mechanism)
        self.versions.itemSelectionChanged.connect(self._show_diff)
        for signal in (state.project_changed, state.models_changed, state.experiments_changed):
            signal.connect(self.refresh)
        self.refresh()

    def refresh(self) -> None:
        project = self.state.project
        contracts = (
            sorted(project.registry.contracts(), key=lambda c: (c.key, c.version))
            if project
            else []
        )
        fill_table(
            self.mechanisms,
            [
                (
                    c.name,
                    c.key,
                    c.version,
                    c.category.value,
                    ", ".join(r.value for r in c.supported_representations),
                )
                for c in contracts
            ],
            payloads=contracts,
        )
        rows = project.list_models() if project else []
        fill_table(
            self.versions,
            [(r["name"], r["version"], r["content_hash"][:12], r["created_at"][:19]) for r in rows],
            payloads=rows,
        )
        self.lineage.clear()
        evidence_rows = []
        if project is not None:
            experiments = project.list_experiments()
            names = {m["id"]: m["name"] for m in rows}
            items: dict[str, QTreeWidgetItem] = {}
            for e in experiments:  # created_at order: parents precede children
                d = project.load_experiment(e["id"])
                item = QTreeWidgetItem(
                    [
                        e["name"],
                        f"{names.get(e['model_id'], '?')} v{e['model_version']}",
                        "; ".join(d.changes_from_parent),
                    ]
                )
                parent = items.get(e["parent_id"]) if e["parent_id"] else None
                (parent.addChild(item) if parent else self.lineage.addTopLevelItem(item))
                items[e["id"]] = item
            self.lineage.expandAll()
            seen = set()
            for r in rows:
                if r["id"] in seen:
                    continue
                seen.add(r["id"])
                model = project.load_model(r["id"])
                for ev in model.graph.evidence:
                    evidence_rows.append(
                        (
                            ev.title or str(ev.id),
                            ev.evidence_type.value,
                            ev.source_identifier or ev.source_url or "—",
                            model.name,
                            "; ".join(ev.limitations),
                        )
                    )
        fill_table(self.evidence, evidence_rows)

    def _inspect_mechanism(self) -> None:
        contract = selected_payload(self.mechanisms)
        if contract is not None:
            self.state.inspect("contract", contract=contract)

    def _show_diff(self) -> None:
        row = selected_payload(self.versions)
        project = self.state.project
        if row is None or project is None:
            return
        version = int(row["version"])
        if version == 1:
            model = project.load_model(row["id"], 1)
            self.version_diff.setPlainText(
                f"{model.name} v1 — initial version\n{len(model.graph.entities)} entities, "
                f"{len(model.graph.relationships)} relationships, {len(model.bindings)} mechanisms"
            )
            return
        versions = project.list_model_versions(row["id"])
        previous = max(v for v in versions if v < version)
        diff = project.diff_model_versions(row["id"], previous, version)
        self.version_diff.setPlainText(str(diff))
