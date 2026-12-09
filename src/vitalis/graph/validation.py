"""Structural and semantic validation of a Living Systems Graph.

Cycles are not errors in biology: feedback loops are reported as information. Only
impossible *execution* dependencies are errors (checked by the model compiler).
"""

from __future__ import annotations

from vitalis.domain.entities import DEFAULT_ENTITY_TYPES, EntityTypeRegistry
from vitalis.domain.evidence import EVIDENCE_BACKED_STATUSES
from vitalis.domain.relationships import (
    DEFAULT_RELATIONSHIP_SEMANTICS,
    Direction,
    RelationshipSemanticsRegistry,
    ScaleRule,
)
from vitalis.domain.scales import DEFAULT_SCALES, ScaleRegistry
from vitalis.domain.units import UnitError, parse_unit
from vitalis.domain.validation import ValidationReport
from vitalis.graph.registry import LivingSystemsGraph
from vitalis.graph.traversal import find_cycles


def validate_graph(
    graph: LivingSystemsGraph,
    *,
    entity_types: EntityTypeRegistry = DEFAULT_ENTITY_TYPES,
    scales: ScaleRegistry = DEFAULT_SCALES,
    semantics: RelationshipSemanticsRegistry = DEFAULT_RELATIONSHIP_SEMANTICS,
) -> ValidationReport:
    report = ValidationReport()
    entities = {e.id: e for e in graph.entities}

    names: dict[str, int] = {}
    for e in entities.values():
        names[e.name] = names.get(e.name, 0) + 1
        if not entity_types.is_known(e.entity_type):
            report.error(
                "entity.unknown_type",
                f"entity '{e.name}' has unregistered type '{e.entity_type}'",
                e.id,
            )
        if not scales.is_known(e.biological_scale):
            report.error(
                "entity.unknown_scale",
                f"entity '{e.name}' has unknown scale '{e.biological_scale}'",
                e.id,
            )
        for ev_id in e.evidence_ids:
            if not graph.has_evidence(ev_id):
                report.error(
                    "evidence.missing", f"entity '{e.name}' cites missing evidence {ev_id}", e.id
                )
        if not e.evidence_ids and e.evidence_status in EVIDENCE_BACKED_STATUSES:
            report.warning(
                "evidence.status_without_evidence",
                f"entity '{e.name}' is marked '{e.evidence_status.value}' but cites no evidence",
                e.id,
            )
        for pname, prop in e.properties.items():
            if prop.allowed_values is not None and prop.value not in prop.allowed_values:
                report.error(
                    "entity.property_invalid_state",
                    f"property '{pname}' of '{e.name}' = {prop.value!r} is not one of "
                    f"{prop.allowed_values}",
                    e.id,
                )
            if prop.valid_range is not None and isinstance(prop.value, int | float):
                lo, hi = prop.valid_range
                if (lo is not None and prop.value < lo) or (hi is not None and prop.value > hi):
                    report.error(
                        "entity.property_out_of_range",
                        f"property '{pname}' of '{e.name}' = {prop.value} outside "
                        f"{prop.valid_range}",
                        e.id,
                    )
        for vname, spec in e.state_schema.items():
            if spec.unit is not None:
                try:
                    parse_unit(spec.unit)
                except UnitError as exc:
                    report.error("units.invalid", f"state variable '{vname}': {exc}", e.id)
    for name, count in names.items():
        if count > 1:
            report.warning(
                "entity.duplicate_name",
                f"{count} entities are named '{name}'; name-based references will be ambiguous",
            )

    for r in graph.relationships:
        src = entities.get(r.source_entity_id)
        dst = entities.get(r.target_entity_id)
        if src is None or dst is None:
            missing = r.source_entity_id if src is None else r.target_entity_id
            report.error(
                "relationship.missing_reference", f"references missing entity {missing}", r.id
            )
            continue
        if r.source_entity_id == r.target_entity_id and r.relationship_type not in {
            "regulates",
            "activates",
            "inhibits",
        }:
            report.warning(
                "relationship.self_loop",
                f"'{src.name}' {r.relationship_type} itself",
                r.id,
            )
        for ev_id in r.evidence_ids:
            if not graph.has_evidence(ev_id):
                report.error(
                    "evidence.missing", f"relationship cites missing evidence {ev_id}", r.id
                )
        sem = semantics.get(r.relationship_type)
        if sem is None:
            report.warning(
                "relationship.unknown_type",
                f"relationship type '{r.relationship_type}' has no registered semantics",
                r.id,
            )
            continue
        if sem.direction is Direction.UNDIRECTED and r.direction is Direction.DIRECTED:
            report.warning(
                "relationship.direction_mismatch",
                f"'{r.relationship_type}' is symmetric but was declared directed",
                r.id,
            )
        if sem.direction is Direction.DIRECTED and r.direction is Direction.UNDIRECTED:
            report.error(
                "relationship.invalid_direction",
                f"'{r.relationship_type}' is directional and cannot be undirected",
                r.id,
            )
        if sem.source_types is not None and src.entity_type not in sem.source_types:
            report.error(
                "relationship.invalid_source_type",
                f"'{src.name}' ({src.entity_type}) cannot be the source of '{r.relationship_type}'",
                r.id,
            )
        if sem.target_types is not None and dst.entity_type not in sem.target_types:
            report.error(
                "relationship.invalid_target_type",
                f"'{dst.name}' ({dst.entity_type}) cannot be the target of '{r.relationship_type}'",
                r.id,
            )
        if (
            sem.scale_rule is ScaleRule.SOURCE_AT_OR_ABOVE_TARGET
            and scales.is_known(src.biological_scale)
            and scales.is_known(dst.biological_scale)
            and scales.rank(src.biological_scale) < scales.rank(dst.biological_scale)
        ):
            report.error(
                "relationship.invalid_scale",
                f"'{src.name}' ({src.biological_scale}) cannot {r.relationship_type} "
                f"'{dst.name}' ({dst.biological_scale})",
                r.id,
            )

    if not report.codes() & {"relationship.missing_reference"}:
        for cycle in find_cycles(graph, semantics.regulatory_types()):
            names_in_cycle = " -> ".join(entities[i].name for i in cycle)
            report.info(
                "graph.feedback_loop",
                f"regulatory feedback loop: {names_in_cycle} -> {entities[cycle[0]].name}",
            )
        containment = find_cycles(graph, {"contains"})
        for cycle in containment:
            report.error(
                "graph.containment_cycle",
                "containment cycle: " + " -> ".join(entities[i].name for i in cycle),
            )
    return report
