"""Calibration tooling (milestone A7).

Fits model parameters to **calibration-set** targets only, and writes the fitted value
back as a :class:`~vitalis.domain.component_provenance.ParameterSource` carrying a
:class:`~vitalis.domain.component_provenance.CalibrationProvenance` (method, dataset,
date, and an uncertainty *range* - never a point value pretending to be exact).

Held-out targets are never fitted. :func:`audit_parameter_sources` proves, for a model,
that every evidence-backed parameter rests only on the declared calibration evidence (or
on an explicit assumption): if any parameter cites evidence outside the calibration set
(for example a held-out target), the audit flags it.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from datetime import datetime
from uuid import UUID

from vitalis.domain.component_provenance import CalibrationProvenance, ParameterSource
from vitalis.domain.identifiers import utc_now
from vitalis.domain.model import ModelDefinition


@dataclass(frozen=True)
class CalibrationTarget:
    """One observable from the frozen calibration set, with its uncertainty."""

    name: str
    value: float
    uncertainty: float  # 1 standard error / half-range on ``value`` (same units)
    dataset_id: str  # stable id of the calibration target / dataset
    note: str = ""


@dataclass(frozen=True)
class FitResult:
    name: str
    value: float
    value_low: float
    value_high: float
    objective: str
    residual: float  # predicted(value) - target.value, in the observable's units

    def provenance(
        self, *, evidence_ids: tuple[UUID, ...], dataset_id: str, at: datetime | None = None
    ) -> ParameterSource:
        """Build a :class:`ParameterSource` recording this fit, citing the calibration
        dataset's evidence."""
        return ParameterSource(
            evidence_ids=evidence_ids,
            calibration=CalibrationProvenance(
                method="least-squares inversion of the model observable (first-order range)",
                dataset_id=dataset_id,
                fitted_at=at or utc_now(),
                value_low=self.value_low,
                value_high=self.value_high,
                objective=self.objective,
                notes=f"residual at the fitted value: {self.residual:.3g}",
            ),
        )


def fit_parameter(
    predict: Callable[[float], float],
    target: CalibrationTarget,
    *,
    bounds: tuple[float, float],
    x0: float | None = None,
) -> FitResult:
    """Fit a single parameter so ``predict(x)`` matches ``target.value``.

    Returns the fitted value and a first-order uncertainty *range* obtained by propagating
    ``target.uncertainty`` through the local slope d(predict)/dx. Only this one calibration
    target is used."""
    from scipy.optimize import minimize_scalar

    lo, hi = bounds
    if not lo < hi:
        raise ValueError("bounds must be (low, high) with low < high")

    def loss(x: float) -> float:
        return (predict(x) - target.value) ** 2

    res = minimize_scalar(loss, bounds=(lo, hi), method="bounded")
    x = float(res.x)
    # local slope by central finite difference, bounded away from the edges
    h = max(1e-6, 1e-4 * (hi - lo))
    xa, xb = max(lo, x - h), min(hi, x + h)
    slope = (predict(xb) - predict(xa)) / (xb - xa)
    # unidentifiable (flat/non-finite slope) -> the range is the whole bound
    unidentifiable = slope == 0 or not _finite(slope)
    dx = (hi - lo) if unidentifiable else abs(target.uncertainty / slope)
    return FitResult(
        name=target.name,
        value=x,
        value_low=max(lo, x - dx),
        value_high=min(hi, x + dx),
        objective=f"minimize (predict - {target.name})^2 against calibration target",
        residual=float(predict(x) - target.value),
    )


def _finite(v: float) -> bool:
    return v == v and v not in (float("inf"), float("-inf"))


# -- audit ---------------------------------------------------------------------------------------
@dataclass(frozen=True)
class ParameterAudit:
    component: str  # binding or bridge label
    parameter: str
    kind: str  # "assumption" | "calibrated" | "evidence"
    evidence_ids: tuple[str, ...]
    within_calibration_set: bool  # True for assumptions and for evidence ⊆ calibration set


@dataclass(frozen=True)
class AuditReport:
    rows: tuple[ParameterAudit, ...] = field(default_factory=tuple)

    @property
    def clean(self) -> bool:
        """True iff no evidence-backed parameter cites evidence outside the calibration
        set (e.g. a held-out target)."""
        return all(r.within_calibration_set for r in self.rows)

    @property
    def offenders(self) -> tuple[ParameterAudit, ...]:
        return tuple(r for r in self.rows if not r.within_calibration_set)

    def by_kind(self) -> dict[str, int]:
        out: dict[str, int] = {}
        for r in self.rows:
            out[r.kind] = out.get(r.kind, 0) + 1
        return out


def audit_parameter_sources(
    model: ModelDefinition, *, calibration_evidence_ids: set[UUID]
) -> AuditReport:
    """Audit every parameter source in ``model``. Each parameter is classified as an
    assumption, a calibrated value, or plain evidence, and checked: an evidence-backed
    parameter is within the calibration set only if all its evidence ids are in
    ``calibration_evidence_ids``. Assumptions are always within the set (they use no
    data). This proves a healthy-model calibration used only calibration-set targets."""
    rows: list[ParameterAudit] = []
    components: list[tuple[str, object]] = []
    components.extend((b.label or "", b) for b in model.bindings.values())
    components.extend((br.label or "", br) for br in model.bridges.values())
    for label, comp in components:
        sources = getattr(comp, "parameter_sources", {})
        for pname, src in sources.items():
            eids = tuple(str(i) for i in src.evidence_ids)
            if src.assumption:
                kind, within = "assumption", True
            else:
                kind = "calibrated" if src.calibration is not None else "evidence"
                within = all(i in calibration_evidence_ids for i in src.evidence_ids)
            rows.append(
                ParameterAudit(
                    component=label,
                    parameter=pname,
                    kind=kind,
                    evidence_ids=eids,
                    within_calibration_set=within,
                )
            )
    return AuditReport(rows=tuple(rows))
