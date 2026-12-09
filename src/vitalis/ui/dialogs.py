"""Dialogs for constructing models without touching data structures directly."""

from __future__ import annotations

import json
from collections.abc import Callable
from typing import Any

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPlainTextEdit,
    QWidget,
)

from vitalis.application.parsing import parse_quantity
from vitalis.domain.bridges import BridgeAggregation, BridgeMapping, MappingKind, ScaleBridge
from vitalis.domain.entities import (
    BiologicalEntity,
    EntityType,
    Property,
    StateKind,
    StateVariableSpec,
)
from vitalis.domain.evidence import EvidenceRecord, EvidenceStatus, EvidenceType
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.relationships import RelationshipType
from vitalis.domain.units import Quantity


class _FormDialog(QDialog):
    def __init__(self, title: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.form = QFormLayout(self)
        self.error = QLabel()
        self.error.setStyleSheet("color: #b00020;")
        self.buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        self.buttons.accepted.connect(self._try_accept)
        self.buttons.rejected.connect(self.reject)

    def finish_layout(self) -> None:
        self.form.addRow(self.error)
        self.form.addRow(self.buttons)

    def _try_accept(self) -> None:
        try:
            self.result_value = self.build()
        except Exception as exc:  # validation errors are shown, not raised
            self.error.setText(str(exc))
            return
        self.accept()

    def build(self) -> Any:
        raise NotImplementedError


class EntityDialog(_FormDialog):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Add entity", parent)
        self.name = QLineEdit()
        self.type = QComboBox()
        self.type.addItems([t.value for t in EntityType])
        self.type.setCurrentText(EntityType.MOLECULE.value)
        self.description = QLineEdit()
        self.volume = QLineEdit("0.15 nL")
        self.states = QLineEdit()
        self.states.setPlaceholderText("e.g. anagen, catagen, telogen, latency")
        self.form.addRow("Name", self.name)
        self.form.addRow("Type", self.type)
        self.form.addRow("Description", self.description)
        self.form.addRow("Volume", self.volume)
        self.form.addRow("States", self.states)
        self.schema_hint = QLabel()
        self.schema_hint.setWordWrap(True)
        self.form.addRow(self.schema_hint)
        self.type.currentTextChanged.connect(self._type_changed)
        self._type_changed(self.type.currentText())
        self.finish_layout()

    def _type_changed(self, entity_type: str) -> None:
        is_env = entity_type == EntityType.ENVIRONMENT
        is_unit = entity_type == EntityType.STRUCTURE
        for widget, visible in ((self.volume, is_env), (self.states, is_unit)):
            widget.setVisible(visible)
            label = self.form.labelForField(widget)
            if label is not None:
                label.setVisible(visible)
        self.schema_hint.setText(
            {
                EntityType.POPULATION: "Populations hold a cell count (initial condition "
                "'<name>:count', unit cells). Connect it to a cell type with 'contains'.",
                EntityType.CELL_TYPE: "Each cell has its own volume ('<name>:volume', e.g. fL); "
                "species it 'contains' become intracellular state.",
                EntityType.ENVIRONMENT: "The shared medium; species it 'contains' are external "
                "concentrations that all cells share.",
                EntityType.STRUCTURE: "A unit of a unit population (e.g. a hair follicle). "
                "List its named states to give it a categorical 'phase' variable; a "
                "population that 'contains' it holds the unit count (unit count).",
            }.get(EntityType(entity_type), "")
        )

    def build(self) -> BiologicalEntity:
        entity_type = self.type.currentText()
        fields: dict[str, Any] = {}
        if entity_type == EntityType.POPULATION:
            fields["state_schema"] = {
                "count": StateVariableSpec(
                    name="count", unit="cells", description="Number of living cells"
                )
            }
        elif entity_type == EntityType.CELL_TYPE:
            fields["state_schema"] = {
                "volume": StateVariableSpec(name="volume", unit="fL", description="Cell volume")
            }
        elif entity_type == EntityType.STRUCTURE and self.states.text().strip():
            values = tuple(v.strip() for v in self.states.text().split(",") if v.strip())
            fields["state_schema"] = {
                "phase": StateVariableSpec(
                    name="phase",
                    description="Named state",
                    kind=StateKind.CATEGORICAL,
                    values=values,
                )
            }
        elif entity_type == EntityType.ENVIRONMENT:
            vol = parse_quantity(self.volume.text())
            fields["properties"] = {"volume": Property(value=vol.value, unit=vol.unit)}
        return BiologicalEntity(
            name=self.name.text().strip(),
            entity_type=entity_type,
            description=self.description.text().strip() or None,
            **fields,
        )


class RelationshipDialog(_FormDialog):
    def __init__(self, model: ModelDefinition, parent: QWidget | None = None) -> None:
        super().__init__("Add relationship", parent)
        self.model = model
        self.source, self.target = QComboBox(), QComboBox()
        for e in sorted(model.graph.entities, key=lambda e: e.name):
            self.source.addItem(f"{e.name} ({e.entity_type})", e.id)
            self.target.addItem(f"{e.name} ({e.entity_type})", e.id)
        self.type = QComboBox()
        self.type.addItems([t.value for t in RelationshipType])
        self.mechanism = QComboBox()
        self.mechanism.addItem("(descriptive only)", None)
        for b in model.bindings.values():
            self.mechanism.addItem(b.ref, b.id)
        self.form.addRow("Source", self.source)
        self.form.addRow("Relationship", self.type)
        self.form.addRow("Target", self.target)
        self.form.addRow("Mechanism", self.mechanism)
        self.form.addRow(
            QLabel(
                "<small>Without a mechanism a relationship is descriptive: it "
                "never changes simulated state.</small>"
            )
        )
        self.finish_layout()

    def build(self) -> tuple[Any, str, Any, Any]:
        if self.source.currentData() is None:
            raise ValueError("the model has no entities yet")
        return (
            self.source.currentData(),
            self.type.currentText(),
            self.target.currentData(),
            self.mechanism.currentData(),
        )


class ReactionDialog(_FormDialog):
    """Bind a registered mechanism to entities. Each port lists eligible entities."""

    def __init__(
        self, model: ModelDefinition, registry: MechanismRegistry, parent: QWidget | None = None
    ) -> None:
        super().__init__("Add mechanism", parent)
        self.model, self.registry = model, registry
        self.label = QLineEdit()
        self.mechanism = QComboBox()
        for c in sorted(registry.contracts(), key=lambda c: (c.key, c.version)):
            self.mechanism.addItem(f"{c.name} ({c.key}@{c.version})", (c.key, c.version))
        self.form.addRow("Label", self.label)
        self.form.addRow("Mechanism", self.mechanism)
        self.port_lists: dict[str, QListWidget] = {}
        self.params: dict[str, QLineEdit] = {}
        self.dynamic: QWidget | None = None
        self.mechanism.currentIndexChanged.connect(self._rebuild)
        self._rebuild()
        self.form.addRow(
            QLabel(
                "<small>Stoichiometry is 1 for each selected entity; edit the "
                "model document for higher-order stoichiometry.</small>"
            )
        )
        self.finish_layout()

    def _rebuild(self) -> None:
        if self.dynamic is not None:
            self.form.removeRow(self.dynamic)  # deletes only the dynamic container
        self.dynamic = QWidget()
        sub = QFormLayout(self.dynamic)
        sub.setContentsMargins(0, 0, 0, 0)
        self.port_lists.clear()
        self.params.clear()
        key, version = self.mechanism.currentData()
        contract = self.registry.get(key, version).contract
        for port in contract.ports:
            lst = QListWidget()
            lst.setSelectionMode(QAbstractItemView.SelectionMode.MultiSelection)
            lst.setMaximumHeight(90)
            for e in sorted(self.model.graph.entities, key=lambda e: e.name):
                if port.accepted_entity_types and e.entity_type not in port.accepted_entity_types:
                    continue
                item = QListWidgetItem(f"{e.name} ({e.entity_type})")
                item.setData(Qt.ItemDataRole.UserRole, e.id)
                lst.addItem(item)
            limit = (
                "any number"
                if port.max_bindings is None
                else f"{port.min_bindings}-{port.max_bindings}"
            )
            sub.addRow(f"{port.name} [{port.role.value}, {limit}]", lst)
            self.port_lists[port.name] = lst
        for p in contract.parameters:
            edit = QLineEdit()
            edit.setPlaceholderText(f"value unit, e.g. 1 {p.unit or '1/s'}")
            sub.addRow(f"{p.name}", edit)
            self.params[p.name] = edit
        self.form.insertRow(2, self.dynamic)

    def build(self) -> MechanismBinding:
        key, version = self.mechanism.currentData()
        params: dict[str, Quantity] = {}
        for name, edit in self.params.items():
            if edit.text().strip():
                params[name] = parse_quantity(edit.text())
        volume_ports = getattr(self.registry.get(key, version), "volume_ports", ())
        ports = {
            name: [
                PortBinding(
                    entity_id=i.data(Qt.ItemDataRole.UserRole),
                    variable="volume" if name in volume_ports else "amount",
                )
                for i in lst.selectedItems()
            ]
            for name, lst in self.port_lists.items()
        }
        label = self.label.text().strip()
        if not label:
            raise ValueError("a label is required")
        if any(b.label == label for b in self.model.bindings.values()):
            raise ValueError(f"label '{label}' is already used")
        return MechanismBinding(
            label=label,
            mechanism_key=key,
            mechanism_version=version,
            ports=ports,
            parameters=params,
        )


class TextDialog(_FormDialog):
    def __init__(
        self, title: str, fields: list[tuple[str, str]], parent: QWidget | None = None
    ) -> None:
        super().__init__(title, parent)
        self.edits = {}
        for label, default in fields:
            edit = QLineEdit(default)
            self.form.addRow(label, edit)
            self.edits[label] = edit
        self.finish_layout()

    def build(self) -> dict[str, str]:
        return {k: e.text().strip() for k, e in self.edits.items()}


class BridgeDialog(_FormDialog):
    """Declare a scale bridge: a cell-level variable sets a cellular mechanism parameter."""

    def __init__(
        self, model: ModelDefinition, registry: MechanismRegistry, parent: QWidget | None = None
    ) -> None:
        super().__init__("Add scale bridge", parent)
        self.model = model
        self.label = QLineEdit()
        self.source = QComboBox()
        for e in sorted(model.graph.entities, key=lambda e: e.name):
            if e.entity_type in (
                EntityType.POPULATION,
                EntityType.CELL_TYPE,
                EntityType.ENVIRONMENT,
            ):
                continue
            self.source.addItem(e.name, e.id)
        self.target = QComboBox()
        for b in sorted(model.bindings.values(), key=lambda b: b.ref):
            mech = registry.get(b.mechanism_key, b.mechanism_version)
            for p in mech.contract.parameters:
                if p.bridgeable:
                    self.target.addItem(f"{b.ref}.{p.name} [{p.unit}]", (b.id, p.name))
        self.kind = QComboBox()
        for k in MappingKind:
            self.kind.addItem(k.value, k.value)
        self.parameters = QLineEdit()
        self.parameters.setPlaceholderText(
            "e.g. baseline = 0 1/h, amplitude = 0.4 1/h, K = 1 mM, n = 2"
        )
        self.aggregation = QComboBox()
        for a in BridgeAggregation:
            self.aggregation.addItem(a.value, a.value)
        self.assumption = QLineEdit()
        self.assumption.setPlaceholderText("Why the source variable controls the parameter")
        for label, w in (
            ("Label", self.label),
            ("Source variable", self.source),
            ("Target parameter", self.target),
            ("Mapping", self.kind),
            ("Mapping parameters", self.parameters),
            ("Aggregation", self.aggregation),
            ("Assumption", self.assumption),
        ):
            self.form.addRow(label, w)
        self.form.addRow(
            QLabel(
                "<small>linear: y = intercept + slope·x; hill: baseline + amplitude·xⁿ/(Kⁿ+xⁿ); "
                "hill_repression: baseline + amplitude·Kⁿ/(Kⁿ+xⁿ). Bridges are recorded as "
                "unvalidated until evidence is attached.</small>"
            )
        )
        self.finish_layout()

    def build(self) -> ScaleBridge:
        label = self.label.text().strip()
        if not label:
            raise ValueError("a label is required")
        if self.source.currentData() is None or self.target.currentData() is None:
            raise ValueError("the model needs a source species and a bridgeable parameter")
        params: dict[str, Quantity] = {}
        for part in self.parameters.text().split(","):
            if not part.strip():
                continue
            name, sep, value = part.partition("=")
            if not sep:
                raise ValueError(f"expected 'name = value unit', got '{part.strip()}'")
            params[name.strip()] = parse_quantity(value)
        binding_id, parameter = self.target.currentData()
        assumption = self.assumption.text().strip()
        return ScaleBridge(
            label=label,
            source=PortBinding(entity_id=self.source.currentData()),
            target_binding_id=binding_id,
            target_parameter=parameter,
            mapping=BridgeMapping(kind=MappingKind(self.kind.currentData()), parameters=params),
            aggregation=BridgeAggregation(self.aggregation.currentData()),
            assumptions=(assumption,) if assumption else (),
        )


class EvidenceDialog(_FormDialog):
    """Cite a new or existing evidence record for an entity, mechanism or bridge."""

    def __init__(self, model: ModelDefinition, parent: QWidget | None = None) -> None:
        super().__init__("Cite evidence", parent)
        self.model = model
        self.target = QComboBox()
        for b in sorted(model.bindings.values(), key=lambda b: b.ref):
            self.target.addItem(f"mechanism: {b.ref}", b.id)
        for br in sorted(model.bridges.values(), key=lambda b: b.label):
            self.target.addItem(f"bridge: {br.label}", br.id)
        for e in sorted(model.graph.entities, key=lambda e: e.name):
            self.target.addItem(f"entity: {e.name}", e.id)
        self.record = QComboBox()
        self.record.addItem("(new record)", None)
        for r in model.graph.evidence:
            self.record.addItem(r.title or r.source_identifier or str(r.id), r.id)
        self.kind = QComboBox()
        for t in EvidenceType:
            self.kind.addItem(t.value, t.value)
        self.title = QLineEdit()
        self.authors = QLineEdit()
        self.authors.setPlaceholderText("comma-separated")
        self.year = QLineEdit()
        self.identifier = QLineEdit()
        self.identifier.setPlaceholderText("DOI, PMID, database accession…")
        self.url = QLineEdit()
        self.claim = QLineEdit()
        self.claim.setPlaceholderText("What this source supports, specifically")
        self.limitation = QLineEdit()
        self.status = QComboBox()
        self.status.addItem("(leave unchanged)", None)
        for st in EvidenceStatus:
            self.status.addItem(st.value, st.value)
        self.new_fields = (
            self.kind,
            self.title,
            self.authors,
            self.year,
            self.identifier,
            self.url,
            self.claim,
            self.limitation,
        )
        for label, w in (
            ("Cited by", self.target),
            ("Record", self.record),
            ("Type", self.kind),
            ("Title", self.title),
            ("Authors", self.authors),
            ("Year", self.year),
            ("Identifier", self.identifier),
            ("URL", self.url),
            ("Supported claim", self.claim),
            ("Limitation", self.limitation),
            ("New status", self.status),
        ):
            self.form.addRow(label, w)
        self.form.addRow(
            QLabel(
                "<small>Status describes the support for this component, not absolute truth. "
                "'supported', 'partially_supported' and 'contradicted' require evidence.</small>"
            )
        )
        self.record.currentIndexChanged.connect(self._record_changed)
        self.finish_layout()

    def _record_changed(self) -> None:
        new = self.record.currentData() is None
        for w in self.new_fields:
            w.setEnabled(new)

    def build(self) -> tuple[Any, EvidenceRecord, EvidenceStatus | None]:
        if self.target.currentData() is None:
            raise ValueError("the model has nothing to cite evidence for yet")
        existing = self.record.currentData()
        if existing is not None:
            record = self.model.graph.get_evidence(existing)
        else:
            if not (self.title.text().strip() or self.identifier.text().strip()):
                raise ValueError("a new record needs a title or an identifier")
            year = self.year.text().strip()
            record = EvidenceRecord(
                evidence_type=EvidenceType(self.kind.currentData()),
                title=self.title.text().strip() or None,
                authors=[a.strip() for a in self.authors.text().split(",") if a.strip()],
                publication_year=int(year) if year else None,
                source_identifier=self.identifier.text().strip() or None,
                source_url=self.url.text().strip() or None,
                supported_claims=[self.claim.text().strip()] if self.claim.text().strip() else [],
                limitations=[self.limitation.text().strip()]
                if self.limitation.text().strip()
                else [],
            )
        status = self.status.currentData()
        return self.target.currentData(), record, EvidenceStatus(status) if status else None


class JsonDialog(_FormDialog):
    """Edit structured fields as JSON; ``parse`` validates and builds the result, so a
    malformed edit is shown as an error instead of being accepted."""

    def __init__(
        self,
        title: str,
        note: str,
        value: dict[str, Any],
        parse: Callable[[dict[str, Any]], Any],
        parent: QWidget | None = None,
    ) -> None:
        super().__init__(title, parent)
        self.parse = parse
        label = QLabel(note)
        label.setWordWrap(True)
        self.form.addRow(label)
        self.editor = QPlainTextEdit(json.dumps(value, indent=2))
        self.editor.setMinimumSize(560, 320)
        self.form.addRow(self.editor)
        self.finish_layout()

    def build(self) -> Any:
        data = json.loads(self.editor.toPlainText() or "{}")
        if not isinstance(data, dict):
            raise ValueError("expected a JSON object")
        return self.parse(data)
