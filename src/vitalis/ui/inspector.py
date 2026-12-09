"""Inspector: shows the model data behind any selected element (spec §14.9)."""

from __future__ import annotations

from html import escape
from typing import Any

from PySide6.QtWidgets import QTextBrowser, QVBoxLayout, QWidget

from vitalis.application.experiments import RunRecord
from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.mechanisms.contract import MechanismContract
from vitalis.domain.model import MechanismBinding, ModelDefinition
from vitalis.ui.state import AppState, InspectTarget


def _h(text: object) -> str:
    return escape(str(text))


def _table(rows: list[tuple[str, object]]) -> str:
    cells = "".join(
        f"<tr><td style='color:#666;padding-right:10px;vertical-align:top'>{_h(k)}</td>"
        f"<td>{v if isinstance(v, _Raw) else _h(v)}</td></tr>"
        for k, v in rows
    )
    return f"<table cellspacing='2'>{cells}</table>"


class _Raw(str):
    """Pre-escaped HTML."""


def _list(items: list[str]) -> _Raw:
    if not items:
        return _Raw("<i>none</i>")
    return _Raw("<ul style='margin:0'>" + "".join(f"<li>{_h(i)}</li>" for i in items) + "</ul>")


def _entity_name(model: ModelDefinition, entity_id: Any) -> str:
    try:
        return model.graph.get_entity(entity_id).name
    except Exception:
        return str(entity_id)


def entity_html(model: ModelDefinition, entity: BiologicalEntity) -> str:
    rels = [
        f"{_entity_name(model, r.source_entity_id)} —{r.relationship_type}→ "
        f"{_entity_name(model, r.target_entity_id)}"
        for r in model.graph.relationships_of(entity.id, direction="both")
    ]
    bindings = [
        f"{b.ref}: {port} ({b.mechanism_key}@{b.mechanism_version})"
        for b in model.bindings.values()
        for port, bound in b.ports.items()
        if any(pb.entity_id == entity.id for pb in bound)
    ]
    initial = [
        f"{ic.variable} = {ic.value}"
        for ic in model.initial_conditions
        if ic.entity_id == entity.id
    ]
    evidence = [
        model.graph.get_evidence(e).title or str(e)
        for e in entity.evidence_ids
        if model.graph.has_evidence(e)
    ]
    props = [
        f"{k} = {p.value}{' ' + p.unit if p.unit else ''}" for k, p in entity.properties.items()
    ]
    return f"<h3>{_h(entity.name)}</h3>" + _table(
        [
            ("type", entity.entity_type),
            ("scale", entity.biological_scale),
            ("description", entity.description or "—"),
            ("evidence status", entity.evidence_status.value),
            ("state variables", ", ".join(entity.state_schema) or "—"),
            ("initial state", _list(initial)),
            ("properties", _list(props)),
            ("relationships", _list(rels)),
            ("mechanisms", _list(bindings)),
            ("evidence", _list(evidence)),
            ("id", entity.id),
        ]
    )


def binding_html(
    model: ModelDefinition, binding: MechanismBinding, contract: MechanismContract | None
) -> str:
    ports = [
        f"{port}: "
        + ", ".join(f"{pb.stoichiometry} {_entity_name(model, pb.entity_id)}" for pb in bound)
        for port, bound in binding.ports.items()
        if bound
    ]
    rows: list[tuple[str, object]] = [
        ("mechanism", f"{binding.mechanism_key}@{binding.mechanism_version}"),
        ("ports", _list(ports)),
        ("parameters", _list([f"{k} = {q}" for k, q in binding.parameters.items()])),
        ("evidence status", binding.evidence_status.value),
        ("binding assumptions", _list(binding.assumptions)),
    ]
    if contract is not None:
        rows += [
            ("contract assumptions", _list(list(contract.assumptions))),
            ("limitations", _list(list(contract.limitations))),
            ("contract hash", contract.content_hash[:16]),
        ]
    return f"<h3>Mechanism binding: {_h(binding.ref)}</h3>" + _table(rows)


def contract_html(contract: MechanismContract) -> str:
    return f"<h3>{_h(contract.name)}</h3>" + _table(
        [
            ("key", f"{contract.key}@{contract.version}"),
            ("category", contract.category.value),
            ("execution", contract.execution_type.value),
            ("representations", ", ".join(r.value for r in contract.supported_representations)),
            ("description", contract.description),
            (
                "ports",
                _list(
                    [
                        f"{p.name} ({p.role.value}, {p.min_bindings}..{p.max_bindings or 'n'})"
                        for p in contract.ports
                    ]
                ),
            ),
            (
                "parameters",
                _list(
                    [
                        f"{p.name}" + (f" [{p.unit}]" if p.unit else "") + f": {p.description}"
                        for p in contract.parameters
                    ]
                ),
            ),
            ("assumptions", _list(list(contract.assumptions))),
            ("limitations", _list(list(contract.limitations))),
            ("implementation", contract.implementation),
            ("content hash", contract.content_hash),
        ]
    )


def run_html(record: RunRecord) -> str:
    return f"<h3>Run {_h(str(record.id)[:8])}</h3>" + _table(
        [
            ("condition", f"{record.condition} (replicate {record.replicate})"),
            ("status", record.status),
            ("seed", record.seed),
            ("model", f"{record.model_id} v{record.model_version}"),
            ("model hash", record.model_hash[:16]),
            ("representation", record.representation),
            (
                "mechanisms",
                _list([f"{m.binding_ref}: {m.key}@{m.version}" for m in record.mechanism_versions]),
            ),
            (
                "overrides",
                _list(
                    [
                        f"{k} = {v['value']} {v['unit']}"
                        for section in record.overrides.values()
                        for k, v in section.items()
                    ]
                ),
            ),
            ("events", _list(list(record.events))),
            (
                "solver",
                f"{record.solver['kind']} ({record.solver.get('method')}) "
                f"rtol={record.solver.get('rtol')}",
            ),
            (
                "resumed from",
                "—" if record.resumed_from_s is None else f"t = {record.resumed_from_s:g} s",
            ),
            (
                "reused from",
                "— (simulated)"
                if record.reused_from is None
                else f"run {str(record.reused_from)[:8]} (identical inputs; not re-simulated)",
            ),
            ("result hash", record.result_hash[:16]),
            (
                "environment",
                f"vitalis {record.environment.vitalis_version}, numpy "
                f"{record.environment.numpy_version}, scipy {record.environment.scipy_version}",
            ),
            ("validation", _list(list(record.validation_issues))),
        ]
    )


class InspectorPanel(QWidget):
    def __init__(self, state: AppState) -> None:
        super().__init__()
        self.state = state
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        self.browser = QTextBrowser()
        self.browser.setOpenExternalLinks(False)
        layout.addWidget(self.browser)
        self.browser.setHtml("<i>Select anything to inspect the model data behind it.</i>")
        state.inspect_requested.connect(self.show_target)

    def show_target(self, target: InspectTarget) -> None:
        p = target.payload
        html = ""
        if target.kind == "entity":
            html = entity_html(p["model"], p["entity"])
        elif target.kind == "binding":
            contract = None
            registry = self.state.project.registry if self.state.project else None
            b: MechanismBinding = p["binding"]
            if registry is not None and registry.has(b.mechanism_key, b.mechanism_version):
                contract = registry.get(b.mechanism_key, b.mechanism_version).contract
            html = binding_html(p["model"], b, contract)
        elif target.kind == "contract":
            html = contract_html(p["contract"])
        elif target.kind == "run":
            html = run_html(p["record"])
        elif target.kind == "variable":
            model: ModelDefinition = p["model"]
            entity = model.graph.get_entity(p["entity_id"])
            parts = [
                f"<p style='color:#555'>Series <b>{_h(p['variable'])}</b> in condition "
                f"<b>{_h(p['condition'])}</b> ({p['n_runs']} replicate(s), "
                f"unit {_h(p['unit'])})</p>",
                entity_html(model, entity),
            ]
            parts += [run_html(r) for r in p.get("records", [])[:3]]
            html = "".join(parts)
        elif target.kind == "text":
            html = f"<h3>{_h(p.get('title', ''))}</h3><pre>{_h(p['text'])}</pre>"
        self.browser.setHtml(html or f"<i>Nothing to show for {target.kind}</i>")
