"""Construct: edit a draft model version with live validation and a change preview.

Saved model versions are immutable. Opening a model for editing creates a draft of the
*next* version (with lineage); saving stores it as a new version. The diff panel always
shows exactly what will change.
"""

from __future__ import annotations

import contextlib
from typing import Any
from uuid import UUID

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from vitalis.application.model_diff import diff_models
from vitalis.application.parsing import parse_quantity
from vitalis.domain.bridges import ScaleBridge
from vitalis.domain.entities import EntityType
from vitalis.domain.evidence import EvidenceRecord
from vitalis.domain.model import MechanismBinding, ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.validation import Severity
from vitalis.simulation.compiler import validate_model
from vitalis.ui.dialogs import (
    BridgeDialog,
    EntityDialog,
    EvidenceDialog,
    JsonDialog,
    ReactionDialog,
    RelationshipDialog,
    TextDialog,
)
from vitalis.ui.state import AppState
from vitalis.ui.widgets import fill_table, heading, hint, make_table, selected_payload


def _cell(table: QTableWidget, row: int, column: int) -> QTableWidgetItem:
    item = table.item(row, column)
    if item is None:
        raise LookupError(f"no table cell at ({row}, {column})")
    return item


SEVERITY_COLORS = {Severity.ERROR: "#b00020", Severity.WARNING: "#a15c00", Severity.INFO: "#1a5fb4"}


class ConstructWorkspace(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        self.saved: ModelDefinition | None = None
        self.draft: ModelDefinition | None = None

        layout = QVBoxLayout(self)
        layout.addWidget(heading("Construct"))
        bar = QHBoxLayout()
        self.model_box = QComboBox()
        self.new_button = QPushButton("New model…")
        self.draft_label = QLabel()
        self.save_button = QPushButton("Save version")
        self.discard_button = QPushButton("Discard changes")
        for w in (QLabel("Model"), self.model_box, self.new_button, self.draft_label):
            bar.addWidget(w)
        bar.addStretch(1)
        bar.addWidget(self.discard_button)
        bar.addWidget(self.save_button)
        layout.addLayout(bar)

        split = QSplitter(Qt.Orientation.Horizontal)
        self.tabs = QTabWidget()
        self.entities = make_table(["Entity", "Type", "Scale", "Description"])
        self.relationships = make_table(["Source", "Relationship", "Target", "Mechanism"])
        self.bindings = make_table(["Label", "Mechanism", "Ports"])
        self.bridges = make_table(["Bridge", "Source -> target", "Mapping", "Status"])
        self.evidence = make_table(["Evidence", "Type", "Source", "Cited by"])
        self.parameters = make_table(["Parameter", "Value", "Unit", "Mechanism"], editable=True)
        self.initial = make_table(["Entity", "Variable", "Value", "Unit"], editable=True)
        self.tabs.addTab(
            self._with_buttons(
                self.entities, [("Add entity…", self.add_entity), ("Remove", self.remove_entity)]
            ),
            "Entities",
        )
        self.tabs.addTab(
            self._with_buttons(
                self.relationships,
                [
                    ("Add relationship…", self.add_relationship),
                    ("Remove", self.remove_relationship),
                ],
            ),
            "Relationships",
        )
        self.tabs.addTab(
            self._with_buttons(
                self.bindings,
                [
                    ("Add mechanism…", self.add_binding),
                    ("Provenance…", self.edit_binding_provenance),
                    ("Remove", self.remove_binding),
                ],
                "Provenance records where each parameter comes from, whether each cited "
                "source supports its claim, and how non-human evidence was transferred.",
            ),
            "Mechanisms",
        )
        self.tabs.addTab(
            self._with_buttons(
                self.bridges,
                [
                    ("Add bridge…", self.add_bridge),
                    ("Provenance…", self.edit_bridge_provenance),
                    ("Remove", self.remove_bridge),
                ],
                "A scale bridge lets a cell's molecular state set a cellular mechanism "
                "parameter. Every bridge states its mapping and assumptions.",
            ),
            "Bridges",
        )
        self.tabs.addTab(
            self._with_buttons(
                self.parameters, [], "Edit Value or Unit cells; changes are validated immediately."
            ),
            "Parameters",
        )
        self.tabs.addTab(
            self._with_buttons(
                self.initial,
                [("Set initial value…", self.add_initial)],
                "Edit Value or Unit cells.",
            ),
            "Initial state",
        )
        self.tabs.addTab(
            self._with_buttons(
                self.evidence,
                [
                    ("Cite evidence…", self.cite_evidence),
                    ("Context and verification…", self.edit_evidence_context),
                ],
                "Evidence records support or contradict entities, mechanisms and bridges. "
                "Changes become part of the next saved version and its diff.",
            ),
            "Evidence",
        )
        self.diff_view = QPlainTextEdit()
        self.diff_view.setReadOnly(True)
        self.tabs.addTab(self.diff_view, "Changes")
        split.addWidget(self.tabs)

        side = QWidget()
        side_layout = QVBoxLayout(side)
        side_layout.setContentsMargins(0, 0, 0, 0)
        rep_bar = QHBoxLayout()
        rep_bar.addWidget(QLabel("<b>Validation</b> for"))
        self.representation = QComboBox()
        for r in Representation:
            self.representation.addItem(r.value, r.value)
        rep_bar.addWidget(self.representation)
        side_layout.addLayout(rep_bar)
        self.issues = QListWidget()
        side_layout.addWidget(self.issues)
        split.addWidget(side)
        split.setSizes([700, 380])
        layout.addWidget(split)

        self.model_box.currentIndexChanged.connect(self._load_selected)
        self.new_button.clicked.connect(self.new_model)
        self.save_button.clicked.connect(self.save_version)
        self.discard_button.clicked.connect(self._load_selected)
        self.representation.currentIndexChanged.connect(self._revalidate)
        self.parameters.itemChanged.connect(self._parameter_edited)
        self.initial.itemChanged.connect(self._initial_edited)
        self.entities.itemSelectionChanged.connect(self._inspect_entity)
        self.bindings.itemSelectionChanged.connect(self._inspect_binding)
        self.bridges.itemSelectionChanged.connect(self._inspect_bridge)
        self.evidence.itemSelectionChanged.connect(self._inspect_evidence)
        self.issues.itemClicked.connect(self._issue_clicked)
        state.project_changed.connect(self.refresh_models)
        state.models_changed.connect(self.refresh_models)
        self.refresh_models()

    # -- layout helpers ----------------------------------------------------------------
    def _with_buttons(
        self, table: QTableWidget, buttons: list[tuple[str, Any]], note: str = ""
    ) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        if note:
            lay.addWidget(hint(note))
        lay.addWidget(table)
        row = QHBoxLayout()
        for text, slot in buttons:
            b = QPushButton(text)
            b.clicked.connect(slot)
            row.addWidget(b)
        row.addStretch(1)
        lay.addLayout(row)
        return w

    # -- model loading -----------------------------------------------------------------
    def refresh_models(self, select: tuple[str, int] | None = None) -> None:
        current = select or self.model_box.currentData()
        self.model_box.blockSignals(True)
        self.model_box.clear()
        for label, model_id, _version in self.state.model_choices():
            self.model_box.addItem(label, model_id)
        if current is not None:
            idx = self.model_box.findData(current[0] if isinstance(current, tuple) else current)
            if idx >= 0:
                self.model_box.setCurrentIndex(idx)
        self.model_box.blockSignals(False)
        self._load_selected()

    def _load_selected(self) -> None:
        model_id = self.model_box.currentData()
        if model_id is None or self.state.project is None:
            self.saved = self.draft = None
        else:
            self.saved = self.state.load_model(model_id)
            self.draft = self.saved.next_version()
            if any(e.entity_type == EntityType.POPULATION for e in self.draft.graph.entities):
                self.representation.blockSignals(True)
                self.representation.setCurrentIndex(
                    self.representation.findData(Representation.CELL_POPULATION.value)
                )
                self.representation.blockSignals(False)
        self._changed()

    def new_model(self) -> None:
        if self.state.project is None:
            QMessageBox.information(self, "VITALIS", "Open or create a project first.")
            return
        dlg = TextDialog("New model", [("Name", ""), ("Description", "")], self)
        if dlg.exec():
            values = dlg.result_value
            if not values["Name"]:
                return
            self.saved = None
            self.draft = ModelDefinition(values["Name"], description=values["Description"] or None)
            self._changed()

    def save_version(self) -> None:
        if self.draft is None or self.state.project is None:
            return
        report = validate_model(self.draft, self.state.project.registry)
        if not report.is_valid:
            answer = QMessageBox.question(
                self,
                "Save with errors?",
                f"The draft has {len(report.errors)} structural error(s). Save anyway? "
                "Invalid versions cannot be simulated.",
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        self.state.project.save_model(self.draft)
        saved = (str(self.draft.id), self.draft.version)
        self.state.status_message.emit(f"Saved {self.draft.name} v{self.draft.version}")
        self.state.models_changed.emit()
        self.refresh_models(select=saved)

    # -- edits ---------------------------------------------------------------------------
    def add_entity(self) -> None:
        if self.draft is None:
            return
        dlg = EntityDialog(self)
        if dlg.exec():
            self.draft.graph.add_entity(dlg.result_value)
            self._changed()

    def remove_entity(self) -> None:
        entity = selected_payload(self.entities)
        if self.draft is None or entity is None:
            return
        used = [
            b.ref
            for b in self.draft.bindings.values()
            if any(pb.entity_id == entity.id for bound in b.ports.values() for pb in bound)
        ]
        if used:
            QMessageBox.warning(
                self,
                "In use",
                f"'{entity.name}' is bound by: {', '.join(used)}. Remove those mechanisms first.",
            )
            return
        self.draft.graph.remove_entity(entity.id, cascade=True)
        self.draft.initial_conditions = [
            ic for ic in self.draft.initial_conditions if ic.entity_id != entity.id
        ]
        self._changed()

    def add_relationship(self) -> None:
        if self.draft is None:
            return
        dlg = RelationshipDialog(self.draft, self)
        if dlg.exec():
            source, rtype, target, mechanism = dlg.result_value
            self.draft.graph.connect(source, rtype, target, mechanism_id=mechanism)
            self._changed()

    def remove_relationship(self) -> None:
        rel = selected_payload(self.relationships)
        if self.draft is not None and rel is not None:
            self.draft.graph.remove_relationship(rel.id)
            self._changed()

    def add_binding(self) -> None:
        if self.draft is None or self.state.project is None:
            return
        dlg = ReactionDialog(self.draft, self.state.project.registry, self)
        if dlg.exec():
            self.draft.add_binding(dlg.result_value)
            self._changed()

    def add_bridge(self) -> None:
        if self.draft is None or self.state.project is None:
            return
        dlg = BridgeDialog(self.draft, self.state.project.registry, self)
        if dlg.exec():
            try:
                self.draft.add_bridge(dlg.result_value)
            except Exception as exc:
                QMessageBox.warning(self, "Invalid bridge", str(exc))
            self._changed()

    def cite_evidence(self) -> None:
        if self.draft is None:
            return
        dlg = EvidenceDialog(self.draft, self)
        if dlg.exec():
            target, record, status = dlg.result_value
            try:
                self.draft.cite_evidence(target, record, status)
            except Exception as exc:
                QMessageBox.warning(self, "Could not cite evidence", str(exc))
            self._changed()

    # -- provenance (Sprint A1) -----------------------------------------------------------
    _PROVENANCE_NOTE = (
        "parameter_sources: {parameter: {evidence_ids: [...]} or {assumption: text}}. "
        "evidence_assessments: {evidence id: {claim, supports: yes|partially|no, notes}}. "
        "species_transfers: {evidence id: {assumption, uncertainty, model_treatment}}."
    )
    _PROVENANCE_FIELDS = ("parameter_sources", "evidence_assessments", "species_transfers")

    def _provenance_value(self, component: MechanismBinding | ScaleBridge) -> dict[str, Any]:
        data = component.model_dump(mode="json")
        return {f: data.get(f, {}) for f in self._PROVENANCE_FIELDS}

    def edit_binding_provenance(self) -> None:
        binding = selected_payload(self.bindings)
        if self.draft is None or binding is None:
            return
        base = binding.model_dump(mode="json")
        dlg = JsonDialog(
            f"Provenance of {binding.ref}",
            self._PROVENANCE_NOTE,
            self._provenance_value(binding),
            lambda d: MechanismBinding.model_validate({**base, **d}),
            self,
        )
        if dlg.exec():
            self.draft.bindings[binding.id] = dlg.result_value
            self._changed()

    def edit_bridge_provenance(self) -> None:
        bridge = selected_payload(self.bridges)
        if self.draft is None or bridge is None:
            return
        base = bridge.model_dump(mode="json")
        dlg = JsonDialog(
            f"Provenance of {bridge.label}",
            self._PROVENANCE_NOTE,
            self._provenance_value(bridge),
            lambda d: ScaleBridge.model_validate({**base, **d}),
            self,
        )
        if dlg.exec():
            self.draft.bridges[bridge.id] = dlg.result_value
            self._changed()

    def edit_evidence_context(self) -> None:
        record = selected_payload(self.evidence)
        if self.draft is None or record is None:
            return
        base = record.model_dump(mode="json")
        fields = ("publication_kind", "context", "verification")
        dlg = JsonDialog(
            f"Context and verification of {record.title or record.id}",
            "context: {species, anatomical_site, disease_context, experimental_system, "
            "cell_or_tissue_type, measurement_method, sample_size, biological_replicates, "
            "time_point, effect_direction, effect_size, uncertainty}. verification: "
            "{database: pubmed|europe_pmc, verified_by, verified_at, doi, pmid, pmcid}: "
            "record it only after checking the record in that database.",
            {f: base.get(f) for f in fields},
            lambda d: EvidenceRecord.model_validate({**base, **d}),
            self,
        )
        if dlg.exec():
            self.draft.graph.replace_evidence(dlg.result_value)
            self._changed()

    def remove_bridge(self) -> None:
        bridge = selected_payload(self.bridges)
        if self.draft is None or bridge is None:
            return
        del self.draft.bridges[bridge.id]
        self._changed()

    def remove_binding(self) -> None:
        binding = selected_payload(self.bindings)
        if self.draft is None or binding is None:
            return
        del self.draft.bindings[binding.id]
        for r in self.draft.graph.relationships:
            if r.mechanism_id == binding.id:
                r.mechanism_id = None
        self._changed()

    def add_initial(self) -> None:
        if self.draft is None:
            return
        dlg = TextDialog("Set initial value", [("Entity name", ""), ("Value", "0 uM")], self)
        if dlg.exec():
            try:
                entity = self.draft.graph.resolve_entity(dlg.result_value["Entity name"])
                self.draft.set_initial(entity.id, parse_quantity(dlg.result_value["Value"]))
            except Exception as exc:
                QMessageBox.warning(self, "Invalid initial value", str(exc))
            self._changed()

    def _parameter_edited(self, item: Any) -> None:
        if self.draft is None:
            return
        binding_id, name = _cell(self.parameters, item.row(), 0).data(Qt.ItemDataRole.UserRole)
        value = _cell(self.parameters, item.row(), 1).text()
        unit = _cell(self.parameters, item.row(), 2).text()
        try:
            self.draft.bindings[binding_id].parameters[name] = parse_quantity(f"{value} {unit}")
        except Exception as exc:
            self.state.status_message.emit(f"Invalid parameter: {exc}")
        self._changed()

    def _initial_edited(self, item: Any) -> None:
        if self.draft is None:
            return
        entity_id, variable = _cell(self.initial, item.row(), 0).data(Qt.ItemDataRole.UserRole)
        value = _cell(self.initial, item.row(), 2).text()
        unit = _cell(self.initial, item.row(), 3).text()
        try:
            self.draft.set_initial(entity_id, parse_quantity(f"{value} {unit}"), variable)
        except Exception as exc:
            self.state.status_message.emit(f"Invalid initial value: {exc}")
        self._changed()

    # -- refresh ---------------------------------------------------------------------------
    def _changed(self) -> None:
        d = self.draft
        if d is None:
            self.draft_label.setText("<i>no model</i>")
            for t in (
                self.entities,
                self.relationships,
                self.bindings,
                self.bridges,
                self.evidence,
                self.parameters,
                self.initial,
            ):
                fill_table(t, [])
            self.issues.clear()
            self.diff_view.setPlainText("")
            self.save_button.setEnabled(False)
            self.discard_button.setEnabled(False)
            return
        g = d.graph
        name = {e.id: e.name for e in g.entities}
        ents = sorted(g.entities, key=lambda e: e.name)
        fill_table(
            self.entities,
            [(e.name, e.entity_type, e.biological_scale, e.description or "") for e in ents],
            payloads=ents,
        )
        rels = g.relationships
        fill_table(
            self.relationships,
            [
                (
                    name.get(r.source_entity_id, "?"),
                    r.relationship_type,
                    name.get(r.target_entity_id, "?"),
                    d.bindings[r.mechanism_id].ref if r.mechanism_id in d.bindings else "",
                )
                for r in rels
            ],
            payloads=rels,
        )
        bindings = sorted(d.bindings.values(), key=lambda b: b.ref)
        fill_table(
            self.bindings,
            [
                (
                    b.ref,
                    f"{b.mechanism_key.split('.')[-1]}@{b.mechanism_version}",
                    "; ".join(
                        f"{p}: {', '.join(name.get(pb.entity_id, '?') for pb in bound)}"
                        for p, bound in b.ports.items()
                        if bound
                    ),
                )
                for b in bindings
            ],
            payloads=bindings,
        )
        refs = {b.id: b.ref for b in bindings}
        bridges = sorted(d.bridges.values(), key=lambda b: b.label)
        fill_table(
            self.bridges,
            [
                (
                    br.label,
                    f"{name.get(br.source.entity_id, '?')} -> "
                    f"{refs.get(br.target_binding_id, '?')}.{br.target_parameter}",
                    br.mapping.describe(),
                    br.validation_status.value,
                )
                for br in bridges
            ],
            payloads=bridges,
        )
        records = sorted(g.evidence, key=lambda r: (r.title or "", str(r.id)))
        fill_table(
            self.evidence,
            [
                (
                    r.title or "—",
                    r.evidence_type.value,
                    r.source_identifier or r.source_url or "",
                    "; ".join(d.evidence_citations(r.id)) or "not cited",
                )
                for r in records
            ],
            payloads=records,
        )
        params = [(b, k, q) for b in bindings for k, q in b.parameters.items()]
        fill_table(
            self.parameters,
            [
                (f"{b.ref}.{k}", f"{q.value:g}", q.unit, f"{b.mechanism_key}@{b.mechanism_version}")
                for b, k, q in params
            ],
            payloads=[(b.id, k) for b, k, _ in params],
            editable_columns={1, 2},
        )
        ics = sorted(d.initial_conditions, key=lambda ic: name.get(ic.entity_id, ""))
        fill_table(
            self.initial,
            [
                (name.get(ic.entity_id, "?"), ic.variable, f"{ic.value.value:g}", ic.value.unit)
                for ic in ics
            ],
            payloads=[(ic.entity_id, ic.variable) for ic in ics],
            editable_columns={2, 3},
        )

        if self.saved is None:
            self.diff_view.setPlainText(f"New model '{d.name}' (v{d.version}, not yet saved)")
            dirty = True
        else:
            diff = diff_models(self.saved, d)
            self.diff_view.setPlainText(str(diff))
            dirty = not diff.is_empty
        self.draft_label.setText(
            f"editing draft <b>v{d.version}</b>"
            + (f" (from v{self.saved.version})" if self.saved else " (new)")
            + (" — <span style='color:#a15c00'>unsaved changes</span>" if dirty else "")
        )
        self.save_button.setEnabled(dirty)
        self.save_button.setText(f"Save as v{d.version}")
        self.discard_button.setEnabled(dirty and self.saved is not None)
        self._revalidate()

    def _revalidate(self) -> None:
        self.issues.clear()
        if self.draft is None or self.state.project is None:
            return
        report = validate_model(
            self.draft,
            self.state.project.registry,
            Representation(self.representation.currentData()),
        )
        if not report.issues:
            item = QListWidgetItem("✓ No issues: the model compiles for this representation.")
            item.setForeground(QColor("#2e7d32"))
            self.issues.addItem(item)
        for issue in sorted(
            report.issues, key=lambda i: ["error", "warning", "info"].index(i.severity.value)
        ):
            item = QListWidgetItem(
                f"{issue.severity.value.upper()}  {issue.message}\n    [{issue.code}]"
            )
            item.setForeground(QColor(SEVERITY_COLORS[issue.severity]))
            item.setData(Qt.ItemDataRole.UserRole, issue.subject_id)
            self.issues.addItem(item)

    def validation_codes(self) -> set[str]:
        if self.draft is None or self.state.project is None:
            return set()
        return validate_model(
            self.draft,
            self.state.project.registry,
            Representation(self.representation.currentData()),
        ).codes()

    # -- inspection ----------------------------------------------------------------------
    def _inspect_entity(self) -> None:
        entity = selected_payload(self.entities)
        if entity is not None and self.draft is not None:
            self.state.inspect("entity", model=self.draft, entity=entity)

    def _inspect_binding(self) -> None:
        binding = selected_payload(self.bindings)
        if binding is not None and self.draft is not None:
            self.state.inspect("binding", model=self.draft, binding=binding)

    def _inspect_bridge(self) -> None:
        bridge = selected_payload(self.bridges)
        if bridge is not None and self.draft is not None:
            self.state.inspect("bridge", model=self.draft, bridge=bridge)

    def _inspect_evidence(self) -> None:
        record = selected_payload(self.evidence)
        if record is not None and self.draft is not None:
            self.state.inspect("evidence", model=self.draft, record=record)

    def _issue_clicked(self, item: QListWidgetItem) -> None:
        subject = item.data(Qt.ItemDataRole.UserRole)
        if not subject or self.draft is None:
            return
        try:
            entity = self.draft.graph.get_entity(UUID(subject))
            self.state.inspect("entity", model=self.draft, entity=entity)
            return
        except Exception:
            pass
        with contextlib.suppress(KeyError):
            self.state.inspect(
                "binding", model=self.draft, binding=self.draft.find_binding(subject)
            )
