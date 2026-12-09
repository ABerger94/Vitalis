"""Review rules (spec: alopecia extension v1.1, §3): preconditions and status.

The project stores review records (``Project.add_review``); this module decides whether
a record may be accepted and what review state a model version has.
"""

from __future__ import annotations

from collections.abc import Iterable
from uuid import UUID

from vitalis.domain.bridges import ScaleBridge
from vitalis.domain.evidence import EvidenceType
from vitalis.domain.mechanisms.registry import MechanismRegistry
from vitalis.domain.model import MechanismBinding, ModelDefinition
from vitalis.domain.representation import Representation
from vitalis.domain.review import (
    ComponentKind,
    ComponentReview,
    ReviewLevel,
    ReviewRecord,
    ReviewStatus,
)
from vitalis.domain.validation import ModelValidationError


def _parameter_names(component: MechanismBinding | ScaleBridge) -> set[str]:
    if isinstance(component, ScaleBridge):
        return set(component.mapping.parameters)
    return set(component.parameters)


def compile_problems(model: ModelDefinition, registry: MechanismRegistry) -> list[str]:
    """Empty if the model compiles (units and contracts valid) for some representation."""
    from vitalis.simulation.factory import compile_for

    first: list[str] = []
    for representation in Representation:
        try:
            compile_for(model, registry, representation)
        except ModelValidationError as exc:
            if not first:
                first = [str(e) for e in exc.report.errors][:3]
            continue
        return []
    return [f"the model does not compile for any representation: {'; '.join(first)}"]


def component_problems(
    model: ModelDefinition, kind: ComponentKind, component_id: UUID, level: ReviewLevel
) -> list[str]:
    """What prevents one component from being reviewed at ``level`` (spec §3.1, §3.4)."""
    c = model.component(kind, component_id)
    ref = c.ref if isinstance(c, MechanismBinding) else c.label
    where = f"{kind.value} '{ref}'"
    problems: list[str] = []
    params = _parameter_names(c)
    for name in sorted(params - set(c.parameter_sources)):
        problems.append(f"{where}: parameter '{name}' has no source (evidence or assumption)")
    for name in sorted(set(c.parameter_sources) - params):
        problems.append(f"{where}: source given for unknown parameter '{name}'")
    referenced = set(c.evidence_ids) | c.provenance_evidence_ids()
    for missing in sorted((i for i in referenced if not model.graph.has_evidence(i)), key=str):
        problems.append(f"{where}: evidence {missing} is not in the model")
    evidence = model.component_evidence(kind, component_id)
    for e in evidence:
        if e.needs_verification:
            problems.append(
                f"{where}: evidence '{e.title or e.id}' is published research whose "
                "bibliographic record is not verified (PubMed or Europe PMC)"
            )
    for eid in c.evidence_ids:
        if eid not in c.evidence_assessments:
            title = model.graph.get_evidence(eid).title if model.graph.has_evidence(eid) else None
            problems.append(
                f"{where}: cited evidence '{title or eid}' has no assessment of the claim "
                "it is cited for"
            )
    if level is ReviewLevel.BIOLOGICALLY_REVIEWED:
        ref_ctx = model.reference_context
        if ref_ctx is None:
            problems.append(f"{where}: the model declares no reference context (species, site)")
        for e in evidence:
            if e.evidence_type in (EvidenceType.SIMPLIFIED_ASSUMPTION,):
                continue
            if e.context is None:
                problems.append(
                    f"{where}: evidence '{e.title or e.id}' records no biological context "
                    "(species, site, experimental system)"
                )
                continue
            if ref_ctx is None:
                continue
            mismatch = []
            if e.context.species.strip().lower() != ref_ctx.species.strip().lower():
                mismatch.append(f"species {e.context.species} vs {ref_ctx.species}")
            if (
                ref_ctx.anatomical_site
                and e.context.anatomical_site
                and e.context.anatomical_site.strip().lower()
                != ref_ctx.anatomical_site.strip().lower()
            ):
                mismatch.append(f"site {e.context.anatomical_site} vs {ref_ctx.anatomical_site}")
            if mismatch and e.id not in c.species_transfers:
                problems.append(
                    f"{where}: evidence '{e.title or e.id}' is from another context "
                    f"({', '.join(mismatch)}) and has no species-transfer annotation"
                )
    return problems


def review_problems(
    record: ReviewRecord, model: ModelDefinition, registry: MechanismRegistry
) -> list[str]:
    """Why ``record`` may not be accepted for ``model`` (empty if it may)."""
    problems: list[str] = []
    if model.id != record.model_id or model.version != record.model_version:
        return ["the review names a different model version"]
    for item in record.scope:
        try:
            current = model.component_hash(item.kind, item.component_id)
        except KeyError:
            problems.append(f"the model has no {item.kind.value} {item.component_id}")
            continue
        if current != item.content_hash:
            problems.append(
                f"{item.kind.value} {item.component_id} has changed since it was reviewed "
                "(content hash differs)"
            )
            continue
        problems += component_problems(model, item.kind, item.component_id, record.level)
    if record.composition:
        if record.model_hash != model.content_hash():
            problems.append("the composition was reviewed for different model content")
        if record.level is not ReviewLevel.BIOLOGICALLY_REVIEWED:
            problems.append("only a biological review can approve a composition")
        scoped = {(i.kind, i.component_id) for i in record.scope}
        missing = [ref for kind, cid, ref in model.components() if (kind, cid) not in scoped]
        if missing:
            problems.append(
                "approving the composition requires reviewing every component in the same "
                f"record; missing: {', '.join(missing)}"
            )
    problems = compile_problems(model, registry) + problems
    return problems


def status_of(model: ModelDefinition, records: Iterable[ReviewRecord]) -> ReviewStatus:
    """Review state of ``model`` given every (non-revoked) review record in the project."""
    active = [r for r in records if r.revokes is None]
    by_hash: dict[str, list[ReviewRecord]] = {}
    for r in active:
        for item in r.scope:
            by_hash.setdefault(item.content_hash, []).append(r)
    components = []
    for kind, cid, ref in model.components():
        h = model.component_hash(kind, cid)
        matching = by_hash.get(h, [])
        level = max((r.level for r in matching), default=ReviewLevel.UNREVIEWED)
        components.append(
            ComponentReview(
                kind=kind,
                component_id=cid,
                ref=ref,
                level=level,
                review_ids=tuple(r.id for r in matching if r.level is level),
                speculative=model.component_speculative(kind, cid),
            )
        )
    overall = min((c.level for c in components), default=ReviewLevel.UNREVIEWED)
    model_hash = model.content_hash()
    composition = any(
        r.composition
        and r.level is ReviewLevel.BIOLOGICALLY_REVIEWED
        and r.model_hash == model_hash
        for r in active
    )
    speculative = tuple(f"{c.kind.value} '{c.ref}'" for c in components if c.speculative)
    # a release resting on speculative components is never labelled scientifically reviewed
    return ReviewStatus(
        model_id=model.id,
        model_version=model.version,
        level=overall,
        components=tuple(components),
        composition_approved=composition and not speculative,
        speculative=speculative,
    )


def speculative_parameters(model: ModelDefinition) -> list[str]:
    """Parameter references (``<binding or bridge>.<parameter>``) of every speculative
    component, for measuring the components' influence by local sensitivity."""
    out = []
    for kind, cid, ref in model.components():
        if model.component_speculative(kind, cid):
            c = model.component(kind, cid)
            out += [f"{ref}.{name}" for name in sorted(_parameter_names(c))]
    return out


def review_template(
    model: ModelDefinition, level: ReviewLevel, refs: list[str] | None = None
) -> dict[str, object]:
    """A review document for a reviewer to complete: the scope is filled in with the
    current content hashes of the named components (all of them if ``refs`` is None)."""
    chosen = [
        (kind, cid, ref)
        for kind, cid, ref in model.components()
        if refs is None or ref in refs or str(cid) in refs
    ]
    if refs is not None and len(chosen) != len(set(refs)):
        known = ", ".join(ref for _, _, ref in model.components())
        raise KeyError(f"unknown component in {refs}; the model has: {known}")
    return {
        "model_id": str(model.id),
        "model_version": model.version,
        "level": level.value,
        "reviewer": {
            "name": "REVIEWER NAME",
            "kind": "human_expert"
            if level is ReviewLevel.BIOLOGICALLY_REVIEWED
            else "human_technical",
            "credentials": "DEGREES, POSITION, FIELD",
            "affiliation": "INSTITUTION",
        },
        "scope": [
            {
                "kind": kind.value,
                "component_id": str(cid),
                "content_hash": model.component_hash(kind, cid),
            }
            for kind, cid, _ in chosen
        ],
        "composition": False,
        "model_hash": model.content_hash(),
        "findings": [],
        "conditions": [],
    }
