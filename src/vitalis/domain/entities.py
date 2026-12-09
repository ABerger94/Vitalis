"""Biological entities: identity, typed properties and declared state variables.

Biological *state* is separated from biological *identity*: an entity describes what
something is; its changing values (concentration, energy, expression) live in the
simulation state and are keyed by ``(entity_id, variable)``.
"""

from __future__ import annotations

from datetime import datetime
from enum import StrEnum
from typing import Any
from uuid import UUID

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    field_validator,
    model_serializer,
    model_validator,
)

from vitalis.domain.evidence import EvidenceStatus
from vitalis.domain.identifiers import new_id, utc_now
from vitalis.domain.scales import BiologicalScale
from vitalis.domain.units import parse_unit


class EntityType(StrEnum):
    MOLECULE = "molecule"
    GENE = "gene"
    RNA = "rna"
    PROTEIN = "protein"
    METABOLITE = "metabolite"
    REACTION = "reaction"
    PATHWAY = "pathway"
    ORGANELLE = "organelle"
    CELL = "cell"
    CELL_TYPE = "cell_type"
    TISSUE = "tissue"
    ORGAN = "organ"
    ORGANISM = "organism"
    POPULATION = "population"
    ENVIRONMENT = "environment"
    ECOSYSTEM = "ecosystem"
    STRUCTURE = "structure"


#: Entity types whose state can be represented as an amount / concentration / count.
MOLECULAR_SPECIES_TYPES: frozenset[str] = frozenset(
    {
        EntityType.MOLECULE,
        EntityType.GENE,
        EntityType.RNA,
        EntityType.PROTEIN,
        EntityType.METABOLITE,
    }
)


class EntityTypeRegistry:
    """Known entity types with their default scale. Extensible by plugins."""

    _DEFAULT_SCALES: dict[str, str] = {
        EntityType.MOLECULE: BiologicalScale.MOLECULAR,
        EntityType.GENE: BiologicalScale.MOLECULAR,
        EntityType.RNA: BiologicalScale.MOLECULAR,
        EntityType.PROTEIN: BiologicalScale.MOLECULAR,
        EntityType.METABOLITE: BiologicalScale.MOLECULAR,
        EntityType.REACTION: BiologicalScale.MOLECULAR,
        EntityType.PATHWAY: BiologicalScale.MOLECULAR,
        EntityType.ORGANELLE: BiologicalScale.SUBCELLULAR,
        EntityType.CELL: BiologicalScale.CELLULAR,
        EntityType.CELL_TYPE: BiologicalScale.CELLULAR,
        EntityType.TISSUE: BiologicalScale.TISSUE,
        EntityType.ORGAN: BiologicalScale.ORGAN,
        EntityType.ORGANISM: BiologicalScale.ORGANISM,
        EntityType.POPULATION: BiologicalScale.POPULATION,
        EntityType.ENVIRONMENT: BiologicalScale.ECOSYSTEM,
        EntityType.ECOSYSTEM: BiologicalScale.ECOSYSTEM,
        EntityType.STRUCTURE: BiologicalScale.SUBCELLULAR,
    }

    def __init__(self) -> None:
        self._types: dict[str, str] = {str(k): str(v) for k, v in self._DEFAULT_SCALES.items()}

    def register(self, entity_type: str, default_scale: str) -> None:
        if entity_type in self._types:
            raise ValueError(f"entity type '{entity_type}' is already registered")
        self._types[entity_type] = default_scale

    def is_known(self, entity_type: str) -> bool:
        return entity_type in self._types

    def default_scale(self, entity_type: str) -> str:
        return self._types[entity_type]


DEFAULT_ENTITY_TYPES = EntityTypeRegistry()


class Property(BaseModel):
    """A typed, optionally unit-bearing, sourced property of an entity."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    value: float | int | bool | str | list[Any] | dict[str, Any] | None
    unit: str | None = None
    uncertainty: float | None = None
    valid_range: tuple[float | None, float | None] | None = None
    allowed_values: list[str] | None = None  # enumerated states
    source_references: list[str] = Field(default_factory=list)

    @field_validator("unit")
    @classmethod
    def _check_unit(cls, v: str | None) -> str | None:
        if v is not None:
            parse_unit(v)
        return v


class StateKind(StrEnum):
    #: A real-valued quantity (amount, concentration, volume, ...).
    CONTINUOUS = "continuous"
    #: One of a fixed set of named states (e.g. the phases of a hair follicle cycle).
    CATEGORICAL = "categorical"
    #: A non-negative whole number (e.g. completed cycles). No unit.
    COUNT = "count"
    #: True or false, stored as 1 or 0. No unit.
    BOOLEAN = "boolean"


class StateVariableSpec(BaseModel):
    """Declares a state variable an entity carries during simulation."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str = "amount"
    description: str | None = None
    unit: str | None = None  # declared/preferred unit; dimension is checked at compile time
    non_negative: bool = True
    #: Continuous (the default) or categorical. Omitted from the saved document when
    #: continuous, so existing models keep their content hashes.
    kind: StateKind = StateKind.CONTINUOUS
    #: The allowed values of a categorical variable, in their canonical order. Omitted
    #: when unset.
    values: tuple[str, ...] | None = None
    #: Inclusive bounds (in ``unit``) the variable must stay within; ``None`` on either
    #: side is unbounded. Omitted when unset.
    valid_range: tuple[float | None, float | None] | None = None
    #: Free-text statement of how uncertain the variable's values are. Omitted when unset.
    uncertainty: str | None = None
    #: Evidence for the variable's definition, units or range. Omitted when empty.
    evidence_ids: tuple[UUID, ...] = ()

    @model_serializer(mode="wrap")
    def _omit_defaults(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if self.kind is StateKind.CONTINUOUS:
            data.pop("kind", None)
        for name in ("values", "valid_range", "uncertainty"):
            if getattr(self, name) is None:
                data.pop(name, None)
        if not self.evidence_ids:
            data.pop("evidence_ids", None)
        return data

    @model_validator(mode="after")
    def _check_kind(self) -> StateVariableSpec:
        if self.kind is StateKind.CATEGORICAL:
            if not self.values or len(self.values) < 2:
                raise ValueError("a categorical state variable needs at least two values")
            if len(set(self.values)) != len(self.values):
                raise ValueError("categorical values must be unique")
            if any(not v or not v.strip() for v in self.values):
                raise ValueError("categorical values must be non-empty names")
            if self.unit is not None:
                raise ValueError("a categorical state variable has no unit")
        elif self.values is not None:
            raise ValueError("only categorical state variables declare values")
        if self.kind in (StateKind.COUNT, StateKind.BOOLEAN) and self.unit not in (None, "1"):
            raise ValueError(f"a {self.kind.value} state variable has no unit")
        if self.valid_range is not None:
            if self.kind in (StateKind.CATEGORICAL, StateKind.BOOLEAN):
                raise ValueError(f"a {self.kind.value} state variable has no numeric range")
            lo, hi = self.valid_range
            if lo is not None and hi is not None and lo > hi:
                raise ValueError(f"valid range lower bound {lo} exceeds upper bound {hi}")
        return self

    @property
    def is_numeric(self) -> bool:
        """Continuous, count and boolean variables hold numbers; categorical do not."""
        return self.kind is not StateKind.CATEGORICAL


class BiologicalEntity(BaseModel):
    """A biological thing with a stable identity.

    Adjacency (relationships, mechanism bindings) is owned by the graph and the model
    definition, not duplicated on the entity, so there is a single authoritative copy.
    """

    model_config = ConfigDict(extra="forbid", validate_assignment=True)

    id: UUID = Field(default_factory=new_id)
    entity_type: str
    name: str = Field(min_length=1)
    description: str | None = None
    biological_scale: str = ""
    properties: dict[str, Property] = Field(default_factory=dict)
    state_schema: dict[str, StateVariableSpec] = Field(default_factory=dict)
    evidence_ids: list[UUID] = Field(default_factory=list)
    evidence_status: EvidenceStatus = EvidenceStatus.UNVALIDATED
    source_references: list[str] = Field(default_factory=list)
    created_at: datetime = Field(default_factory=utc_now)
    updated_at: datetime = Field(default_factory=utc_now)

    def model_post_init(self, __context: Any) -> None:
        if not self.biological_scale and DEFAULT_ENTITY_TYPES.is_known(self.entity_type):
            self.biological_scale = DEFAULT_ENTITY_TYPES.default_scale(self.entity_type)
        if not self.state_schema and self.entity_type in MOLECULAR_SPECIES_TYPES:
            self.state_schema = {"amount": StateVariableSpec()}
