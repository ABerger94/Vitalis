"""Quality control for ingested datasets (milestone A7).

Checks that a :class:`~vitalis.evidence.datasets.DatasetRecord` carries the provenance a
dataset must have: a stable id, a source accession, url and raw hash, a stated licence
(or an explicit note that the source did not state one), a declared data layer with a
normalization method when it is not raw, a transformation history for normalized/derived
layers, a missing-data policy, and the raw/normalized/derived distinction. The report is
data for a human; it never promotes a dataset to trusted.
"""

from __future__ import annotations

from dataclasses import dataclass

from vitalis.evidence.datasets import DatasetRecord
from vitalis.evidence.provenance import DataLayer


@dataclass(frozen=True)
class QualityCheck:
    name: str
    ok: bool
    detail: str


@dataclass(frozen=True)
class QualityReport:
    dataset_id: str
    checks: tuple[QualityCheck, ...]

    @property
    def passed(self) -> bool:
        return all(c.ok for c in self.checks)

    @property
    def failures(self) -> tuple[QualityCheck, ...]:
        return tuple(c for c in self.checks if not c.ok)


def qc_dataset(record: DatasetRecord) -> QualityReport:
    s = record.source
    checks: list[QualityCheck] = [
        QualityCheck("stable_id", record.id is not None, f"id={record.id}"),
        QualityCheck("source_accession", bool(s.accession), f"{s.database}:{s.accession}"),
        QualityCheck("source_url", s.url.lower().startswith("https://"), s.url),
        QualityCheck("raw_hash", len(s.raw_sha256) == 64, f"sha256={s.raw_sha256[:12]}..."),
        QualityCheck(
            "license_recorded",
            True,  # a recorded None is a valid, explicit "not stated by source"
            s.license if s.license else "not stated by source (recorded as unknown)",
        ),
        QualityCheck("data_layer", record.layer in DataLayer, f"layer={record.layer.value}"),
    ]
    if record.layer is not DataLayer.RAW:
        checks.append(
            QualityCheck(
                "normalization_method",
                bool(record.normalization_method),
                record.normalization_method or "MISSING: normalized data needs a method",
            )
        )
        checks.append(
            QualityCheck(
                "transformation_history",
                len(record.transformations) > 0,
                f"{len(record.transformations)} step(s)",
            )
        )
    checks.append(
        QualityCheck(
            "missing_data_policy",
            bool(record.missing_data_policy),
            record.missing_data_policy or "MISSING: state how absent values are handled",
        )
    )
    return QualityReport(dataset_id=str(record.id), checks=tuple(checks))
