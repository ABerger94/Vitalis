"""Causal scale bridges: explicit, mathematically defined links between scales.

A bridge maps a state variable at one scale (for example an intracellular ATP
concentration) to a parameter of a mechanism at another scale (for example a cell's
growth rate). Every bridge declares its mapping function, units, the assumptions it
makes, what it approximates or discards, and its validation status. It is a model of a
coupling, not a claim that the real system follows the same causal chain (spec §8).

Bridges are evaluated continuously (at every right-hand-side evaluation), so they
assume the cellular response follows the molecular state without delay
(quasi-steady state). That assumption is recorded with every bridge.
"""

from __future__ import annotations

from enum import StrEnum
from typing import Any
from uuid import UUID

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, model_validator

from vitalis.domain.component_provenance import ComponentProvenance
from vitalis.domain.evidence import EvidenceStatus
from vitalis.domain.hill import hill_fraction
from vitalis.domain.identifiers import new_id
from vitalis.domain.model import PortBinding
from vitalis.domain.units import DIMENSIONLESS, Quantity, Unit, UnitError, parse_unit
from vitalis.domain.validation import ValidationReport


class MappingKind(StrEnum):
    #: y = intercept + slope * x
    LINEAR = "linear"
    #: y = baseline + amplitude * x^n / (K^n + x^n)       (activation)
    HILL = "hill"
    #: y = baseline + amplitude * K^n / (K^n + x^n)       (repression)
    HILL_REPRESSION = "hill_repression"


#: Parameters each mapping requires, and whether they carry the source (x) or output (y)
#: dimensions. ``n`` is dimensionless.
_MAPPING_PARAMETERS: dict[MappingKind, dict[str, str]] = {
    MappingKind.LINEAR: {"intercept": "y", "slope": "y/x"},
    MappingKind.HILL: {"baseline": "y", "amplitude": "y", "K": "x", "n": "1"},
    MappingKind.HILL_REPRESSION: {"baseline": "y", "amplitude": "y", "K": "x", "n": "1"},
}


class BridgeAggregation(StrEnum):
    #: The source is read per individual; each cell gets its own target value.
    PER_INDIVIDUAL = "per_individual"
    #: The source is a shared environment variable; all individuals get the same value.
    SHARED = "shared"


class BridgeMapping(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    kind: MappingKind
    parameters: dict[str, Quantity]

    @model_validator(mode="after")
    def _check_parameters(self) -> BridgeMapping:
        expected = set(_MAPPING_PARAMETERS[self.kind])
        if set(self.parameters) != expected:
            raise ValueError(
                f"mapping '{self.kind.value}' needs parameters {sorted(expected)}, "
                f"got {sorted(self.parameters)}"
            )
        if "n" in self.parameters:
            n = self.parameters["n"]
            if n.parsed_unit.dimensions != DIMENSIONLESS or n.value <= 0:
                raise ValueError("Hill coefficient n must be a positive dimensionless number")
        if "K" in self.parameters and self.parameters["K"].value <= 0:
            raise ValueError("half-saturation constant K must be positive")
        return self

    def describe(self) -> str:
        p = self.parameters
        if self.kind is MappingKind.LINEAR:
            return f"y = {p['intercept']} + {p['slope']} * x"
        core = "x^n/(K^n + x^n)" if self.kind is MappingKind.HILL else "K^n/(K^n + x^n)"
        return f"y = {p['baseline']} + {p['amplitude']} * {core}, K={p['K']}, n={p['n'].value:g}"


class ScaleBridge(ComponentProvenance):
    """A declared, testable link from a state variable to a mechanism parameter."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    id: UUID = Field(default_factory=new_id)
    label: str = Field(min_length=1)
    #: The molecular (or environment) state variable read by the bridge.
    source: PortBinding
    #: The mechanism binding and the (bridgeable) parameter the bridge supplies.
    target_binding_id: UUID
    target_parameter: str
    mapping: BridgeMapping
    aggregation: BridgeAggregation = BridgeAggregation.PER_INDIVIDUAL
    #: How often the target is updated. Only continuous coupling exists so far.
    update: str = "continuous"
    assumptions: tuple[str, ...] = ()
    #: What the bridge discards, approximates or infers (spec §8 requires this).
    approximations: tuple[str, ...] = ()
    uncertainty: str | None = None
    evidence_ids: tuple[UUID, ...] = ()
    validation_status: EvidenceStatus = EvidenceStatus.UNVALIDATED

    @model_validator(mode="after")
    def _check_update(self) -> ScaleBridge:
        if self.update != "continuous":
            raise ValueError("only continuous bridges are supported")
        return self

    @property
    def standard_assumptions(self) -> tuple[str, ...]:
        return (
            "The target responds to the source without delay (quasi-steady state).",
            *self.assumptions,
        )


class CompiledMapping:
    """A mapping in SI units, vectorized over individuals."""

    def __init__(self, mapping: BridgeMapping) -> None:
        self.kind = mapping.kind
        self.p = {k: q.to_si() for k, q in mapping.parameters.items()}

    def __call__(self, x: np.ndarray) -> np.ndarray:
        p = self.p
        x = np.maximum(np.asarray(x, dtype=float), 0.0) if self.kind != "linear" else x
        if self.kind is MappingKind.LINEAR:
            return np.asarray(p["intercept"] + p["slope"] * x, dtype=float)
        frac = hill_fraction(x, p["K"], p["n"], repression=self.kind is not MappingKind.HILL)
        return np.asarray(p["baseline"] + p["amplitude"] * frac, dtype=float)


def check_mapping_units(
    mapping: BridgeMapping, source_unit: Unit, ref: str, report: ValidationReport
) -> Unit | None:
    """Dimensional analysis of a mapping; returns the output unit (SI dims) or None."""
    roles = _MAPPING_PARAMETERS[mapping.kind]
    output: Unit | None = None
    for name, role in roles.items():
        if role == "y":
            u = mapping.parameters[name].parsed_unit
            if output is None:
                output = u
            elif u.dimensions != output.dimensions:
                report.error(
                    "bridge.units",
                    f"mapping parameters {sorted(n for n, r in roles.items() if r == 'y')} "
                    "must share the output dimensions",
                    ref,
                )
                return None
    for name, role in roles.items():
        u = mapping.parameters[name].parsed_unit
        try:
            if role == "x":
                u.conversion_factor_to(source_unit)
            elif role == "y/x":
                assert output is not None  # every mapping declares an output-unit parameter
                expected = tuple(
                    a - b for a, b in zip(output.dimensions, source_unit.dimensions, strict=True)
                )
                if u.dimensions != expected:
                    raise UnitError(f"slope must have output/source dimensions, got {u}")
        except UnitError as exc:
            report.error("bridge.units", f"mapping parameter '{name}': {exc}", ref)
            return None
    return output


def bridge_output_quantity(bridge: ScaleBridge, source_value: Quantity) -> Quantity:
    """The bridge output for one source value, as a Quantity in SI units."""
    x = source_value.to_si()
    y = float(CompiledMapping(bridge.mapping)(np.array([x]))[0])
    ref = parse_unit(_output_unit_text(bridge.mapping))
    return Quantity(value=y / ref.factor, unit=_output_unit_text(bridge.mapping))


def _output_unit_text(mapping: BridgeMapping) -> str:
    name = next(n for n, role in _MAPPING_PARAMETERS[mapping.kind].items() if role == "y")
    return mapping.parameters[name].unit


def bridge_documents(bridges: dict[UUID, ScaleBridge]) -> list[dict[str, Any]]:
    return [b.model_dump(mode="json") for b in sorted(bridges.values(), key=lambda b: str(b.id))]
