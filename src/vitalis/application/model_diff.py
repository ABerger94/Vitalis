"""Structured differences between two model versions."""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel, Field

from vitalis.domain.model import ModelDefinition
from vitalis.graph.serialization import VOLATILE_KEYS


class Change(BaseModel):
    kind: str  # added | removed | changed
    #: entity | relationship | evidence | binding | bridge | initial_condition | model
    section: str
    subject: str
    details: list[str] = Field(default_factory=list)

    def __str__(self) -> str:
        sign = {"added": "+", "removed": "-", "changed": "~"}[self.kind]
        extra = f" ({'; '.join(self.details)})" if self.details else ""
        return f"{sign} {self.section} {self.subject}{extra}"


class ModelDiff(BaseModel):
    from_version: int
    to_version: int
    changes: list[Change] = Field(default_factory=list)

    @property
    def is_empty(self) -> bool:
        return not self.changes

    def __str__(self) -> str:
        head = f"model v{self.from_version} -> v{self.to_version}"
        return (
            "\n".join([head, *(f"  {c}" for c in self.changes)])
            if self.changes
            else f"{head}: no changes"
        )


def _clean(d: Any) -> Any:
    if isinstance(d, dict):
        return {k: _clean(v) for k, v in d.items() if k not in VOLATILE_KEYS}
    if isinstance(d, list):
        return [_clean(v) for v in d]
    return d


def _field_changes(a: dict[str, Any], b: dict[str, Any], prefix: str = "") -> list[str]:
    out: list[str] = []
    for key in sorted(set(a) | set(b)):
        va, vb = a.get(key), b.get(key)
        if va == vb:
            continue
        if isinstance(va, dict) and isinstance(vb, dict):
            out.extend(_field_changes(va, vb, f"{prefix}{key}."))
        else:
            out.append(f"{prefix}{key}: {va!r} -> {vb!r}")
    return out


def diff_models(old: ModelDefinition, new: ModelDefinition) -> ModelDiff:
    da, db = _clean(old.to_document()), _clean(new.to_document())
    names = {e["id"]: e["name"] for e in da["graph"]["entities"] + db["graph"]["entities"]}
    diff = ModelDiff(from_version=old.version, to_version=new.version)

    for field in ("name", "description", "assumptions"):
        if da.get(field) != db.get(field):
            diff.changes.append(
                Change(
                    kind="changed",
                    section="model",
                    subject=field,
                    details=[f"{da.get(field)!r} -> {db.get(field)!r}"],
                )
            )

    def label(section: str, item: dict[str, Any]) -> str:
        if section == "entity":
            return f"'{item['name']}'"
        if section == "relationship":
            return (
                f"'{names.get(item['source_entity_id'], '?')}' {item['relationship_type']} "
                f"'{names.get(item['target_entity_id'], '?')}'"
            )
        if section == "binding":
            name = item.get("label") or item["id"]
            return f"'{name}' ({item['mechanism_key']}@{item['mechanism_version']})"
        if section == "bridge":
            return f"'{item.get('label') or item['id']}'"
        if section == "initial_condition":
            return f"'{names.get(item['entity_id'], item['entity_id'])}.{item['variable']}'"
        return f"'{item.get('title') or item['id']}'"

    sections = [
        ("entity", da["graph"]["entities"], db["graph"]["entities"], "id"),
        ("relationship", da["graph"]["relationships"], db["graph"]["relationships"], "id"),
        ("evidence", da["graph"]["evidence"], db["graph"]["evidence"], "id"),
        ("binding", da["bindings"], db["bindings"], "id"),
        ("bridge", da.get("bridges", []), db.get("bridges", []), "id"),
    ]
    for section, items_a, items_b, key in sections:
        ma, mb = {i[key]: i for i in items_a}, {i[key]: i for i in items_b}
        for k in sorted(mb.keys() - ma.keys()):
            diff.changes.append(
                Change(kind="added", section=section, subject=label(section, mb[k]))
            )
        for k in sorted(ma.keys() - mb.keys()):
            diff.changes.append(
                Change(kind="removed", section=section, subject=label(section, ma[k]))
            )
        for k in sorted(ma.keys() & mb.keys()):
            if ma[k] != mb[k]:
                diff.changes.append(
                    Change(
                        kind="changed",
                        section=section,
                        subject=label(section, mb[k]),
                        details=_field_changes(ma[k], mb[k]),
                    )
                )

    ia = {(i["entity_id"], i["variable"]): i for i in da["initial_conditions"]}
    ib = {(i["entity_id"], i["variable"]): i for i in db["initial_conditions"]}
    for k in sorted(ib.keys() - ia.keys()):
        diff.changes.append(
            Change(
                kind="added", section="initial_condition", subject=label("initial_condition", ib[k])
            )
        )
    for k in sorted(ia.keys() - ib.keys()):
        diff.changes.append(
            Change(
                kind="removed",
                section="initial_condition",
                subject=label("initial_condition", ia[k]),
            )
        )
    for k in sorted(ia.keys() & ib.keys()):
        if ia[k] != ib[k]:
            diff.changes.append(
                Change(
                    kind="changed",
                    section="initial_condition",
                    subject=label("initial_condition", ib[k]),
                    details=_field_changes(ia[k]["value"], ib[k]["value"], "value."),
                )
            )
    return diff
