"""Inspector: shows the model data behind any selected element (spec §14.9)."""

from __future__ import annotations

from html import escape
from typing import Any

from PySide6.QtWidgets import QTextBrowser, QVBoxLayout, QWidget

from vitalis.application.experiments import RunRecord
from vitalis.domain.bridges import ScaleBridge
from vitalis.domain.component_provenance import ComponentProvenance
from vitalis.domain.entities import BiologicalEntity
from vitalis.domain.evidence import EvidenceRecord
from vitalis.domain.mechanisms.contract import MechanismContract
from vitalis.domain.model import MechanismBinding, ModelDefinition
from vitalis.domain.review import ComponentReview, ReviewLevel, ReviewStatus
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


def _level(level: ReviewLevel) -> str:
    return level.value.replace("_", " ")


def _evidence_name(model: ModelDefinition, evidence_id: Any) -> str:
    if model.graph.has_evidence(evidence_id):
        return model.graph.get_evidence(evidence_id).title or str(evidence_id)
    return f"{evidence_id} (not in model)"


def provenance_rows(
    model: ModelDefinition, component: ComponentProvenance
) -> list[tuple[str, object]]:
    """Parameter sources, evidence assessments and species transfers of a component."""
    sources = [
        f"{name}: "
        + (
            "evidence " + ", ".join(_evidence_name(model, e) for e in src.evidence_ids)
            if src.evidence_ids
            else f"assumption: {src.assumption}"
        )
        for name, src in sorted(component.parameter_sources.items())
    ]
    assessments = [
        f"{_evidence_name(model, e)}: supports {a.supports} — {a.claim}"
        + (f" ({a.notes})" if a.notes else "")
        for e, a in component.evidence_assessments.items()
    ]
    transfers = [
        f"{_evidence_name(model, e)}: {t.assumption}; uncertainty: {t.uncertainty}; "
        f"model treatment: {t.model_treatment}"
        for e, t in component.species_transfers.items()
    ]
    return [
        ("parameter sources", _list(sources)),
        ("evidence assessments", _list(assessments)),
        ("species transfers", _list(transfers)),
    ]


def review_rows(review: ComponentReview | None) -> list[tuple[str, object]]:
    if review is None:
        return []
    level = _level(review.level)
    if review.speculative:
        level += " — speculative: never part of a scientifically reviewed release"
    return [
        ("review", level),
        ("review records", _list([str(i)[:8] for i in review.review_ids])),
    ]


def binding_html(
    model: ModelDefinition,
    binding: MechanismBinding,
    contract: MechanismContract | None,
    review: ComponentReview | None = None,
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
        *review_rows(review),
        *provenance_rows(model, binding),
    ]
    if contract is not None:
        rows += [
            ("contract assumptions", _list(list(contract.assumptions))),
            ("limitations", _list(list(contract.limitations))),
            ("contract hash", contract.content_hash[:16]),
        ]
    return f"<h3>Mechanism binding: {_h(binding.ref)}</h3>" + _table(rows)


def bridge_html(
    model: ModelDefinition, bridge: ScaleBridge, review: ComponentReview | None = None
) -> str:
    return f"<h3>Scale bridge: {_h(bridge.label)}</h3>" + _table(
        [
            ("mapping", bridge.mapping.describe()),
            ("target parameter", bridge.target_parameter),
            ("validation status", bridge.validation_status.value),
            ("evidence", _list([_evidence_name(model, e) for e in bridge.evidence_ids])),
            *review_rows(review),
            *provenance_rows(model, bridge),
        ]
    )


def evidence_html(model: ModelDefinition, record: EvidenceRecord) -> str:
    rows: list[tuple[str, object]] = [
        ("type", record.evidence_type.value),
        ("publication", record.publication_kind.value if record.publication_kind else "—"),
        ("authors", ", ".join(record.authors) or "—"),
        ("year", record.publication_year or "—"),
        ("source", record.source_identifier or record.source_url or "—"),
        ("claims", _list(record.supported_claims)),
        ("limitations", _list(record.limitations)),
        ("cited by", _list(model.evidence_citations(record.id))),
    ]
    v = record.verification
    if v is not None:
        ids = ", ".join(
            f"{k} {x}" for k, x in (("DOI", v.doi), ("PMID", v.pmid), ("PMCID", v.pmcid)) if x
        )
        rows.append(
            (
                "verification",
                f"verified in {v.database} by {v.verified_by} on "
                f"{v.verified_at:%Y-%m-%d} ({ids}); bibliographic only, not claim support",
            )
        )
    elif record.needs_verification:
        rows.append(("verification", "NOT VERIFIED — not usable for a technical review"))
    c = record.context
    if c is None:
        rows.append(("context", "not recorded — required for a biological review"))
    else:
        rows += [(k, v) for k, v in c.model_dump(mode="json").items() if v is not None]
    if record.speculative:
        rows.append(("speculative", "yes — excluded from scientifically reviewed releases"))
    rows.append(("id", record.id))
    return f"<h3>Evidence: {_h(record.title or record.id)}</h3>" + _table(rows)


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


def run_review_text(record: RunRecord) -> str:
    r = record.review
    if r is None:
        return "not recorded (run predates review tracking)"
    text = f"{r.release_label} at recording time"
    if r.speculative:
        text += "; speculative components: " + ", ".join(r.speculative)
    return text


def run_html(record: RunRecord, current: ReviewStatus | None = None) -> str:
    rows: list[tuple[str, object]] = [("review", run_review_text(record))]
    if current is not None:
        rows.append(("review now", current.release_label))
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
            *rows,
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
            html = binding_html(p["model"], b, contract, self._component_review(p["model"], b.id))
        elif target.kind == "bridge":
            br: ScaleBridge = p["bridge"]
            html = bridge_html(p["model"], br, self._component_review(p["model"], br.id))
        elif target.kind == "evidence":
            html = evidence_html(p["model"], p["record"])
        elif target.kind == "contract":
            html = contract_html(p["contract"])
        elif target.kind == "run":
            html = run_html(p["record"], self._current_review(p["record"]))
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

    def _status(self, model: ModelDefinition) -> ReviewStatus | None:
        if self.state.project is None:
            return None
        try:
            return self.state.project.review_status(model)
        except Exception:
            return None

    def _component_review(
        self, model: ModelDefinition, component_id: Any
    ) -> ComponentReview | None:
        status = self._status(model)
        if status is None:
            return None
        return next((c for c in status.components if c.component_id == component_id), None)

    def _current_review(self, record: RunRecord) -> ReviewStatus | None:
        if self.state.project is None:
            return None
        try:
            model = self.state.project.load_model(record.model_id, record.model_version)
        except Exception:
            return None
        return self._status(model)
