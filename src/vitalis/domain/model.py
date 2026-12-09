"""Model definitions: a Living Systems Graph plus executable mechanism bindings.

The model document is the authoritative, versioned description of a biological system.
Its content hash (which excludes volatile timestamps) identifies it in experiments.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
from uuid import UUID

from pydantic import BaseModel, ConfigDict, Field

from vitalis.domain.evidence import EvidenceRecord, EvidenceStatus
from vitalis.domain.identifiers import new_id
from vitalis.domain.units import Quantity

if TYPE_CHECKING:
    from vitalis.domain.bridges import ScaleBridge
    from vitalis.graph.registry import LivingSystemsGraph


class PortBinding(BaseModel):
    """Binds one entity state variable to a mechanism port."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    entity_id: UUID
    variable: str = "amount"
    stoichiometry: int = Field(default=1, ge=1)


class MechanismBinding(BaseModel):
    """An instance of a mechanism contract applied to specific entities.

    ``mechanism_version`` pins the exact contract version; upgrading a mechanism is an
    explicit model edit, never an implicit side effect of a library update.
    """

    model_config = ConfigDict(extra="forbid")

    id: UUID = Field(default_factory=new_id)
    label: str | None = None
    mechanism_key: str
    mechanism_version: str
    ports: dict[str, list[PortBinding]] = Field(default_factory=dict)
    parameters: dict[str, Quantity] = Field(default_factory=dict)
    evidence_ids: list[UUID] = Field(default_factory=list)
    evidence_status: EvidenceStatus = EvidenceStatus.UNVALIDATED
    assumptions: list[str] = Field(default_factory=list)

    @property
    def ref(self) -> str:
        return self.label or str(self.id)


class InitialCondition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    entity_id: UUID
    variable: str = "amount"
    value: Quantity


class ModelDefinition:
    """A versioned biological model.

    ``graph`` holds entities, relationships and evidence; ``bindings`` hold executable
    mechanisms; ``initial_conditions`` hold the baseline state.
    """

    def __init__(
        self,
        name: str,
        graph: LivingSystemsGraph | None = None,
        *,
        id: UUID | None = None,
        version: int = 1,
        description: str | None = None,
        assumptions: list[str] | None = None,
    ) -> None:
        from vitalis.graph.registry import LivingSystemsGraph

        self.id: UUID = id or new_id()
        self.name = name
        self.version = version
        self.description = description
        self.graph: LivingSystemsGraph = graph if graph is not None else LivingSystemsGraph()
        self.bindings: dict[UUID, MechanismBinding] = {}
        self.initial_conditions: list[InitialCondition] = []
        #: Causal scale bridges (molecular state -> cellular mechanism parameters).
        self.bridges: dict[UUID, ScaleBridge] = {}
        self.assumptions: list[str] = list(assumptions or [])
        #: Lineage: {"version": n, "content_hash": h} of the version this was derived from.
        self.derived_from: dict[str, Any] | None = None

    # -- construction helpers ---------------------------------------------------------
    def add_binding(self, binding: MechanismBinding) -> MechanismBinding:
        if binding.id in self.bindings:
            raise ValueError(f"binding {binding.id} already exists")
        if binding.label and any(b.label == binding.label for b in self.bindings.values()):
            raise ValueError(f"binding label '{binding.label}' is already used")
        self.bindings[binding.id] = binding
        return binding

    def add_bridge(self, bridge: ScaleBridge) -> ScaleBridge:
        if bridge.id in self.bridges:
            raise ValueError(f"bridge {bridge.id} already exists")
        if any(b.label == bridge.label for b in self.bridges.values()):
            raise ValueError(f"bridge label '{bridge.label}' is already used")
        self.bridges[bridge.id] = bridge
        return bridge

    def cite_evidence(
        self,
        target_id: UUID,
        record: EvidenceRecord,
        status: EvidenceStatus | None = None,
    ) -> None:
        """Attach ``record`` to an entity, mechanism binding or scale bridge.

        The record is added to the graph if it is new. ``status`` (optional) updates the
        target's evidence status; statuses that assert support or contradiction are only
        accepted together with evidence, which this call guarantees.
        """
        if not self.graph.has_evidence(record.id):
            self.graph.add_evidence(record)
        if target_id in self.bindings:
            b = self.bindings[target_id]
            if record.id not in b.evidence_ids:
                b.evidence_ids.append(record.id)
            if status is not None:
                b.evidence_status = status
        elif target_id in self.bridges:
            br = self.bridges[target_id]
            ids = br.evidence_ids if record.id in br.evidence_ids else (*br.evidence_ids, record.id)
            self.bridges[target_id] = br.model_copy(
                update={
                    "evidence_ids": tuple(ids),
                    "validation_status": status or br.validation_status,
                }
            )
        elif self.graph.has_entity(target_id):
            e = self.graph.get_entity(target_id)
            changes: dict[str, Any] = {}
            if record.id not in e.evidence_ids:
                changes["evidence_ids"] = [*e.evidence_ids, record.id]
            if status is not None:
                changes["evidence_status"] = status
            if changes:
                self.graph.update_entity(target_id, **changes)
        else:
            raise KeyError(f"no entity, binding or bridge with id {target_id}")

    def evidence_citations(self, evidence_id: UUID) -> list[str]:
        """Human-readable names of everything that cites ``evidence_id``."""
        out = [f"entity '{e.name}'" for e in self.graph.entities if evidence_id in e.evidence_ids]
        out += [
            f"mechanism '{b.ref}'" for b in self.bindings.values() if evidence_id in b.evidence_ids
        ]
        out += [
            f"bridge '{b.label}'" for b in self.bridges.values() if evidence_id in b.evidence_ids
        ]
        return out

    def set_initial(self, entity_id: UUID, value: Quantity, variable: str = "amount") -> None:
        self.initial_conditions = [
            ic
            for ic in self.initial_conditions
            if not (ic.entity_id == entity_id and ic.variable == variable)
        ]
        self.initial_conditions.append(
            InitialCondition(entity_id=entity_id, variable=variable, value=value)
        )

    def next_version(self) -> ModelDefinition:
        """A deep, editable copy with ``version + 1`` and recorded lineage.

        Saved versions are immutable; every edit to a saved model goes through here.
        """
        doc = self.to_document()
        doc["version"] = self.version + 1
        doc["derived_from"] = {"version": self.version, "content_hash": self.content_hash()}
        return ModelDefinition.from_document(doc)

    def copy(self) -> ModelDefinition:
        return ModelDefinition.from_document(self.to_document())

    def find_binding(self, ref: str) -> MechanismBinding:
        matches = [b for b in self.bindings.values() if ref in (b.label, str(b.id))]
        if len(matches) != 1:
            raise KeyError(f"no unique mechanism binding matches '{ref}'")
        return matches[0]

    # -- serialization -----------------------------------------------------------------
    def to_document(self) -> dict[str, Any]:
        from vitalis.graph.serialization import graph_to_dict

        doc: dict[str, Any] = {
            "format": "vitalis-model",
            "schema_version": 1,
            "id": str(self.id),
            "name": self.name,
            "version": self.version,
            "description": self.description,
            "assumptions": list(self.assumptions),
            "graph": graph_to_dict(self.graph),
            "bindings": [
                b.model_dump(mode="json")
                for b in sorted(self.bindings.values(), key=lambda b: str(b.id))
            ],
            "initial_conditions": [
                ic.model_dump(mode="json")
                for ic in sorted(
                    self.initial_conditions, key=lambda ic: (str(ic.entity_id), ic.variable)
                )
            ],
        }
        if self.derived_from is not None:  # omitted when absent: keeps v1 hashes stable
            doc["derived_from"] = dict(self.derived_from)
        if self.bridges:  # omitted when empty, for the same reason
            from vitalis.domain.bridges import bridge_documents

            doc["bridges"] = bridge_documents(self.bridges)
        return doc

    @classmethod
    def from_document(cls, doc: dict[str, Any]) -> ModelDefinition:
        from vitalis.graph.serialization import graph_from_dict

        if doc.get("format") != "vitalis-model":
            raise ValueError("not a VITALIS model document")
        if doc.get("schema_version") != 1:
            raise ValueError(f"unsupported model schema version {doc.get('schema_version')}")
        model = cls(
            doc["name"],
            graph_from_dict(doc["graph"]),
            id=UUID(doc["id"]),
            version=int(doc["version"]),
            description=doc.get("description"),
            assumptions=doc.get("assumptions", []),
        )
        for b in doc.get("bindings", []):
            model.add_binding(MechanismBinding.model_validate(b))
        model.derived_from = doc.get("derived_from")
        if doc.get("bridges"):
            from vitalis.domain.bridges import ScaleBridge

            for bd in doc["bridges"]:
                model.add_bridge(ScaleBridge.model_validate(bd))
        model.initial_conditions = [
            InitialCondition.model_validate(ic) for ic in doc.get("initial_conditions", [])
        ]
        return model

    def content_hash(self) -> str:
        from vitalis.graph.serialization import content_hash

        return content_hash(self.to_document())
