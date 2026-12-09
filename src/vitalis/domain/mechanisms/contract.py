"""Mechanism contracts: the declared interface of a biological process.

A contract is immutable. Changing anything about a mechanism means publishing a new
version; finalized experiments record the exact contract hash they executed against.
"""

from __future__ import annotations

import hashlib
import json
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

from vitalis.domain.identifiers import stable_id
from vitalis.domain.representation import Representation
from vitalis.domain.units import parse_unit

_SEMVER = r"^\d+\.\d+\.\d+$"


class MechanismCategory(StrEnum):
    CHEMICAL = "chemical"
    METABOLIC = "metabolic"
    REGULATORY = "regulatory"
    TRANSPORT = "transport"
    CELLULAR = "cellular"
    SPATIAL = "spatial"
    GENETIC = "genetic"
    EVOLUTIONARY = "evolutionary"
    ECOLOGICAL = "ecological"


class ExecutionType(StrEnum):
    #: Produces a flux (rate); integrated by continuous or stochastic solvers.
    REACTION_FLUX = "reaction_flux"
    #: Produces discrete events for individuals (division, death).
    DISCRETE_EVENT = "discrete_event"
    #: Continuous rule evaluated for every individual (growth, membrane transport).
    AGENT_RULE = "agent_rule"
    #: Moves an individual unit from one named state to another as a discrete event
    #: (unit-population representation).
    STATE_TRANSITION = "state_transition"
    #: Computes new values of a unit's variables from its variables and the shared
    #: environment whenever the unit takes a given state transition (unit population).
    TRANSITION_RULE = "transition_rule"
    #: Computes derived shared environment variables from other environment variables
    #: whenever an environment input changes (unit population; decision D8).
    ENVIRONMENT_RULE = "environment_rule"


class PortRole(StrEnum):
    CONSUMED = "consumed"  # stoichiometrically decreased by the flux
    PRODUCED = "produced"  # stoichiometrically increased by the flux
    MODIFIER = "modifier"  # read but not changed (enzymes, regulators)


class PortDefinition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    role: PortRole
    description: str = ""
    accepted_entity_types: tuple[str, ...] | None = None
    min_bindings: int = Field(default=1, ge=0)
    max_bindings: int | None = 1  # None = unbounded


class ParameterDefinition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    description: str = ""
    #: Canonical unit used in documentation. The *required dimension* may depend on
    #: the binding (e.g. mass-action order) and is checked by ``Mechanism.validate``.
    unit: str | None = None
    required: bool = True
    non_negative: bool = True
    lower_bound: float | None = None  # in ``unit``
    upper_bound: float | None = None  # in ``unit``
    #: May be supplied by a scale bridge as a function of model state (see
    #: :mod:`vitalis.domain.bridges`). Omitted from the contract document when False,
    #: so contracts published before bridges existed keep their content hashes.
    bridgeable: bool = False

    @model_serializer(mode="wrap")
    def _omit_default_bridgeable(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if not self.bridgeable:
            data.pop("bridgeable", None)
        return data

    @field_validator("unit")
    @classmethod
    def _check_unit(cls, v: str | None) -> str | None:
        if v is not None:
            parse_unit(v)
        return v


class ConstraintDefinition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    kind: str  # e.g. "non_negative_state", "conservation", "range"
    description: str


class MechanismContract(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    key: str = Field(pattern=r"^[a-z0-9_]+(\.[a-z0-9_]+)+$")
    version: str = Field(pattern=_SEMVER)
    name: str
    description: str
    category: MechanismCategory
    execution_type: ExecutionType
    supported_representations: tuple[Representation, ...]
    ports: tuple[PortDefinition, ...]
    parameters: tuple[ParameterDefinition, ...]
    constraints: tuple[ConstraintDefinition, ...] = ()
    operating_conditions: dict[str, Any] = Field(default_factory=dict)
    evidence_ids: tuple[UUID, ...] = ()
    assumptions: tuple[str, ...] = ()
    limitations: tuple[str, ...] = ()
    #: Dotted path of the implementing class, recorded for provenance.
    implementation: str

    @model_validator(mode="after")
    def _unique_names(self) -> MechanismContract:
        for label, names in (
            ("port", [p.name for p in self.ports]),
            ("parameter", [p.name for p in self.parameters]),
        ):
            if len(names) != len(set(names)):
                raise ValueError(f"duplicate {label} names in contract {self.key}")
        return self

    @property
    def id(self) -> UUID:
        return stable_id(f"mechanism:{self.key}@{self.version}")

    @property
    def input_ports(self) -> tuple[PortDefinition, ...]:
        return tuple(p for p in self.ports if p.role is not PortRole.PRODUCED)

    @property
    def output_ports(self) -> tuple[PortDefinition, ...]:
        return tuple(p for p in self.ports if p.role is not PortRole.MODIFIER)

    def port(self, name: str) -> PortDefinition | None:
        return next((p for p in self.ports if p.name == name), None)

    def parameter(self, name: str) -> ParameterDefinition | None:
        return next((p for p in self.parameters if p.name == name), None)

    @property
    def content_hash(self) -> str:
        payload = json.dumps(self.model_dump(mode="json"), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(payload.encode()).hexdigest()
