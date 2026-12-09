"""Model definitions: a Living Systems Graph plus executable mechanism bindings.

The model document is the authoritative, versioned description of a biological system.
Its content hash (which excludes volatile timestamps) identifies it in experiments.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, ClassVar, Literal
from uuid import UUID

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
    model_validator,
)

from vitalis.domain.component_provenance import (
    _PROVENANCE_FIELDS,
    ComponentProvenance,
    ReferenceContext,
)
from vitalis.domain.evidence import (
    SPECULATIVE_STATUSES,
    EvidenceRecord,
    EvidenceStatus,
)
from vitalis.domain.identifiers import new_id
from vitalis.domain.units import Quantity

if TYPE_CHECKING:
    from vitalis.domain.bridges import ScaleBridge
    from vitalis.domain.review import ComponentKind
    from vitalis.graph.registry import LivingSystemsGraph


class PortBinding(BaseModel):
    """Binds one entity state variable to a mechanism port."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    entity_id: UUID
    variable: str = "amount"
    stoichiometry: int = Field(default=1, ge=1)


class StateUpdate(BaseModel):
    """A change a transition makes to one of the moving unit's numeric variables.

    Applied to every unit that takes the transition, at the moment it fires: the
    variable is set to, increased by or multiplied by ``value``. ``name`` makes the
    value addressable (``<binding>.<name>``) for overrides and sensitivity analysis."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str = Field(pattern=r"^[a-z][a-z0-9_]*$")
    entity_id: UUID
    variable: str = Field(min_length=1)
    operation: Literal["set", "add", "multiply"]
    value: Quantity

    @model_validator(mode="after")
    def _check(self) -> StateUpdate:
        if self.operation == "multiply" and not self.value.parsed_unit.is_dimensionless:
            raise ValueError("a multiply update needs a dimensionless factor")
        return self


class StateTransition(BaseModel):
    """The named-state change a state-transition mechanism makes to a unit.

    The categorical variable is the one bound to the mechanism's ``unit`` port. When
    the transition fires, the unit leaves ``source`` and enters ``target`` and its
    phase age restarts at zero. ``event`` names a countable event that happens at the
    transition (e.g. ``shedding`` when a telogen hair is released)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    source: str = Field(min_length=1)
    target: str = Field(min_length=1)
    event: str | None = Field(default=None, pattern=r"^[a-z][a-z0-9_]*$")
    #: Changes made to the unit's numeric variables when it takes this transition.
    #: Omitted from the document when empty, so existing models keep their hashes.
    updates: tuple[StateUpdate, ...] = ()

    @model_serializer(mode="wrap")
    def _omit_empty(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if not self.updates:
            data.pop("updates", None)
        return data

    @model_validator(mode="after")
    def _distinct(self) -> StateTransition:
        if self.source == self.target:
            raise ValueError("a transition must change state (source equals target)")
        names = [u.name for u in self.updates]
        if len(names) != len(set(names)):
            raise ValueError("update names must be unique within a transition")
        return self


class MechanismBinding(ComponentProvenance):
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
    #: State-transition mechanisms only: which named state change this binding makes.
    #: Omitted from the document when unset.
    transition: StateTransition | None = None

    omitted_when_empty: ClassVar[tuple[str, ...]] = (*_PROVENANCE_FIELDS, "transition")

    @property
    def ref(self) -> str:
        return self.label or str(self.id)


class InitialDistribution(BaseModel):
    """Spread of a unit variable's starting values across the units of a population.

    ``lognormal``: each unit draws its value from a log-normal distribution whose mean is
    the initial condition's value and whose coefficient of variation is ``cv``."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    kind: Literal["lognormal"] = "lognormal"
    cv: float = Field(gt=0)


class InitialCondition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    entity_id: UUID
    variable: str = "amount"
    value: Quantity
    #: Unit populations only: per-unit spread around ``value``. Omitted when unset.
    distribution: InitialDistribution | None = None

    @model_serializer(mode="wrap")
    def _omit_distribution(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if self.distribution is None:
            data.pop("distribution", None)
        return data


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
        #: The biological context the model describes (e.g. human scalp); evidence from
        #: other contexts needs a species-transfer annotation to be reviewed biologically.
        self.reference_context: ReferenceContext | None = None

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

    def set_initial(
        self,
        entity_id: UUID,
        value: Quantity,
        variable: str = "amount",
        *,
        distribution: InitialDistribution | None = None,
    ) -> None:
        self.initial_conditions = [
            ic
            for ic in self.initial_conditions
            if not (ic.entity_id == entity_id and ic.variable == variable)
        ]
        self.initial_conditions.append(
            InitialCondition(
                entity_id=entity_id, variable=variable, value=value, distribution=distribution
            )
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
        if self.reference_context is not None:  # omitted when unset, for the same reason
            doc["reference_context"] = self.reference_context.model_dump(mode="json")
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
        if doc.get("reference_context") is not None:
            model.reference_context = ReferenceContext.model_validate(doc["reference_context"])
        return model

    def content_hash(self) -> str:
        from vitalis.graph.serialization import content_hash

        return content_hash(self.to_document())

    # -- reviewable components (spec: alopecia extension v1.1, §3) ----------------------
    def components(self) -> list[tuple[ComponentKind, UUID, str]]:
        """Every reviewable component: (kind, id, human-readable reference)."""
        from vitalis.domain.review import ComponentKind

        out = [(ComponentKind.BINDING, b.id, b.ref) for b in self.bindings.values()]
        out += [(ComponentKind.BRIDGE, b.id, b.label) for b in self.bridges.values()]
        return sorted(out, key=lambda c: (c[0].value, c[2], str(c[1])))

    def component(self, kind: ComponentKind, component_id: UUID) -> MechanismBinding | ScaleBridge:
        from vitalis.domain.review import ComponentKind

        table: dict[UUID, Any] = self.bindings if kind is ComponentKind.BINDING else self.bridges
        if component_id not in table:
            raise KeyError(f"model has no {kind.value} {component_id}")
        return table[component_id]  # type: ignore[no-any-return]

    def component_evidence(self, kind: ComponentKind, component_id: UUID) -> list[EvidenceRecord]:
        """Evidence a component cites or names in its provenance, sorted by id."""
        c = self.component(kind, component_id)
        ids = set(c.evidence_ids) | c.provenance_evidence_ids()
        return [
            self.graph.get_evidence(i) for i in sorted(ids, key=str) if self.graph.has_evidence(i)
        ]

    def component_hash(self, kind: ComponentKind, component_id: UUID) -> str:
        """Content hash of a component *and the evidence it relies on*: a review pins
        this, so editing the component or any evidence it cites voids the review."""
        from vitalis.graph.serialization import content_hash

        c = self.component(kind, component_id)
        return content_hash(
            {
                "kind": kind.value,
                "component": c.model_dump(mode="json"),
                "evidence": [
                    e.model_dump(mode="json") for e in self.component_evidence(kind, component_id)
                ],
            }
        )

    def component_speculative(self, kind: ComponentKind, component_id: UUID) -> bool:
        """Whether a component rests on speculative or artificial evidence or status."""
        c = self.component(kind, component_id)
        status = c.evidence_status if hasattr(c, "evidence_status") else c.validation_status
        if status in SPECULATIVE_STATUSES:
            return True
        return any(e.speculative for e in self.component_evidence(kind, component_id))
