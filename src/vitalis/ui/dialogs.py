"""Dialogs for constructing models without touching data structures directly."""

from __future__ import annotations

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
    QWidget,
)

from vitalis.application.parsing import parse_quantity
from vitalis.domain.entities import BiologicalEntity, EntityType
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
        self.form.addRow("Name", self.name)
        self.form.addRow("Type", self.type)
        self.form.addRow("Description", self.description)
        self.finish_layout()

    def build(self) -> BiologicalEntity:
        return BiologicalEntity(
            name=self.name.text().strip(),
            entity_type=self.type.currentText(),
            description=self.description.text().strip() or None,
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
        ports = {
            name: [
                PortBinding(entity_id=i.data(Qt.ItemDataRole.UserRole)) for i in lst.selectedItems()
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
