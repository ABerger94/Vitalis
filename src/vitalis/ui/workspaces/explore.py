"""Explore: browse entities by scale and type, inspect relationships and evidence."""

from __future__ import annotations

from uuid import UUID

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from vitalis.domain.model import ModelDefinition
from vitalis.domain.scales import DEFAULT_SCALES
from vitalis.ui.state import AppState
from vitalis.ui.widgets import fill_table, heading, make_table, selected_payload

ALL = "(all)"


class ExploreWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        self.model: ModelDefinition | None = None
        layout = QVBoxLayout(self)
        layout.addWidget(heading("Explore"))

        bar = QHBoxLayout()
        self.model_box = QComboBox()
        self.scale_box = QComboBox()
        self.type_box = QComboBox()
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search names…")
        for label, w in (
            ("Model", self.model_box),
            ("Scale", self.scale_box),
            ("Type", self.type_box),
            ("", self.search),
        ):
            if label:
                bar.addWidget(QLabel(label))
            bar.addWidget(w, 1 if w is self.search else 0)
        layout.addLayout(bar)

        split = QSplitter(Qt.Orientation.Vertical)
        self.entities = make_table(["Entity", "Type", "Scale", "Evidence", "Relationships"])
        self.relationships = make_table(
            ["Source", "Relationship", "Target", "Mechanism", "Confidence"]
        )
        split.addWidget(self.entities)
        split.addWidget(self.relationships)
        layout.addWidget(split)

        self.model_box.currentIndexChanged.connect(self._load_model)
        for w in (self.scale_box, self.type_box):
            w.currentIndexChanged.connect(self._refresh_entities)
        self.search.textChanged.connect(self._refresh_entities)
        self.entities.itemSelectionChanged.connect(self._entity_selected)
        self.relationships.itemSelectionChanged.connect(self._relationship_selected)
        state.project_changed.connect(self.refresh)
        state.models_changed.connect(self.refresh)
        self.refresh()

    def refresh(self) -> None:
        current = self.model_box.currentData()
        self.model_box.blockSignals(True)
        self.model_box.clear()
        for label, model_id, version in self.state.model_choices():
            self.model_box.addItem(label, (model_id, version))
        if current is not None:
            idx = self.model_box.findData(current)
            if idx >= 0:
                self.model_box.setCurrentIndex(idx)
        self.model_box.blockSignals(False)
        self._load_model()

    def _load_model(self) -> None:
        data = self.model_box.currentData()
        self.model = None if data is None else self.state.load_model(*data)
        for box, values in (
            (self.scale_box, DEFAULT_SCALES.names()),
            (
                self.type_box,
                sorted({e.entity_type for e in self.model.graph.entities}) if self.model else [],
            ),
        ):
            box.blockSignals(True)
            box.clear()
            box.addItems([ALL, *values])
            box.blockSignals(False)
        self._refresh_entities()

    def _refresh_entities(self) -> None:
        if self.model is None:
            fill_table(self.entities, [])
            fill_table(self.relationships, [])
            return
        scale, etype = self.scale_box.currentText(), self.type_box.currentText()
        query = self.search.text().strip().lower()
        g = self.model.graph
        rows = [
            e
            for e in sorted(
                g.entities,
                key=lambda e: (
                    DEFAULT_SCALES.rank(e.biological_scale)
                    if DEFAULT_SCALES.is_known(e.biological_scale)
                    else 99,
                    e.name,
                ),
            )
            if (scale == ALL or e.biological_scale == scale)
            and (etype == ALL or e.entity_type == etype)
            and (not query or query in e.name.lower())
        ]
        fill_table(
            self.entities,
            [
                (
                    e.name,
                    e.entity_type,
                    e.biological_scale,
                    e.evidence_status.value,
                    sum(1 for _ in g.relationships_of(e.id, direction="both")),
                )
                for e in rows
            ],
            payloads=rows,
        )
        self._show_relationships(None)

    def _show_relationships(self, entity_id: UUID | None) -> None:
        if self.model is None:
            return
        g = self.model.graph
        rels = (
            list(g.relationships_of(entity_id, direction="both")) if entity_id else g.relationships
        )
        fill_table(
            self.relationships,
            [
                (
                    g.get_entity(r.source_entity_id).name,
                    r.relationship_type,
                    g.get_entity(r.target_entity_id).name,
                    self.model.bindings[r.mechanism_id].ref
                    if r.mechanism_id in self.model.bindings
                    else "",
                    "" if r.confidence is None else f"{r.confidence:.2f}",
                )
                for r in rels
            ],
            payloads=rels,
        )

    def _entity_selected(self) -> None:
        entity = selected_payload(self.entities)
        if entity is not None and self.model is not None:
            self._show_relationships(entity.id)
            self.state.inspect("entity", model=self.model, entity=entity)

    def _relationship_selected(self) -> None:
        rel = selected_payload(self.relationships)
        if rel is None or self.model is None:
            return
        if rel.mechanism_id in self.model.bindings:
            self.state.inspect(
                "binding", model=self.model, binding=self.model.bindings[rel.mechanism_id]
            )
        else:
            self.state.inspect(
                "entity", model=self.model, entity=self.model.graph.get_entity(rel.target_entity_id)
            )
