"""End-to-end evidence-pipeline demonstration (milestone A7).

Runs one real published dataset and its publication through the whole pipeline -
ingest -> normalize -> register -> quality control -> claim proposal -> review state -
with full provenance, and audits the healthy hair-cycle model's parameter sources
against the calibration set. The same function backs the CLI (``vitalis evidence-demo``,
live network) and the integration test (recorded fixtures, offline).
"""

from __future__ import annotations

from dataclasses import dataclass

from vitalis.biology.hair.cycle import build_hair_cycle, halloy_2000
from vitalis.domain.evidence import EvidenceRecord
from vitalis.evidence.calibration import AuditReport, audit_parameter_sources
from vitalis.evidence.claims import ProposedClaim, propose_claims
from vitalis.evidence.datasets import DatasetRecord, DatasetRegistry
from vitalis.evidence.ingestion import Transport, fetch_europepmc, fetch_geo_series
from vitalis.evidence.normalization import normalize_europepmc, normalize_geo
from vitalis.evidence.quality import QualityReport, qc_dataset

#: The demo dataset: a real GEO series on dermal-papilla transcriptomes from balding and
#: non-balding scalp, and its publication.
GEO_UID = "200066664"  # GSE66664
PUBLICATION_PMID = "27060448"
RETRIEVED_BY = "vitalis-evidence-demo/1.0"


@dataclass(frozen=True)
class DemoResult:
    dataset: DatasetRecord
    publication: EvidenceRecord
    quality: QualityReport
    claims: tuple[ProposedClaim, ...]
    audit: AuditReport
    registry_size: int


def run_pipeline_demo(*, transport: Transport, retrieved_by: str = RETRIEVED_BY) -> DemoResult:
    """Ingest, normalize, register, QC, and propose claims for the demo dataset, then
    audit the healthy model's calibration. Pure with respect to its ``transport``."""
    # 1. ingest (raw bytes + provenance) and 2. normalize
    dataset = normalize_geo(
        fetch_geo_series(GEO_UID, transport=transport), retrieved_by=retrieved_by
    )
    publication = normalize_europepmc(
        fetch_europepmc(PUBLICATION_PMID, transport=transport), retrieved_by=retrieved_by
    )
    # 3. register (idempotent; a conflicting re-register would raise)
    registry = DatasetRegistry()
    registry.register(dataset)
    registry.register(dataset)  # idempotent
    # 4. quality control
    quality = qc_dataset(dataset)
    # 5. claim proposal (all PROPOSED; trust needs human review, A1)
    claims = tuple(propose_claims(publication))
    # audit the healthy model: only the calibration source (C1 = R2) is allowed
    audit = audit_parameter_sources(
        build_hair_cycle(follicles=100), calibration_evidence_ids={halloy_2000().id}
    )
    return DemoResult(
        dataset=dataset,
        publication=publication,
        quality=quality,
        claims=claims,
        audit=audit,
        registry_size=len(registry),
    )


def format_demo(result: DemoResult) -> str:
    ds, pub = result.dataset, result.publication
    ver = pub.verification
    assert ver is not None, "ingested publication must carry bibliographic verification"
    lines = [
        "VITALIS evidence pipeline (milestone A7)",
        "=" * 44,
        "",
        f"1. DATASET  {ds.source.accession}  [{ds.source.database}]",
        f"   {ds.title}",
        f"   platform={ds.platform} samples={ds.sample_count} layer={ds.layer.value}",
        f"   provenance: sha256={ds.source.raw_sha256[:16]}... "
        f"licence={ds.source.license or 'not stated'} retrieved={ds.source.retrieved_at.date()}",
        f"   {ds.notes}",
        "",
        f"2. PUBLICATION  {pub.source_identifier}  ({pub.publication_year})",
        f"   {pub.title}",
        f"   verified={ver.database} pmid={ver.pmid} doi={ver.doi}  (bibliographic identity only)",
        "",
        f"3. QUALITY CONTROL: {'PASS' if result.quality.passed else 'FAIL'} "
        f"({len(result.quality.checks)} checks)",
        *[f"   - {c.name}: {'ok' if c.ok else 'FAIL'} ({c.detail})" for c in result.quality.checks],
        "",
        f"4. PROPOSED CLAIMS ({len(result.claims)}) - PROPOSED; trust needs human review (A1):",
        *[
            f"   - [{c.status.value}/"
            f"{c.evidence_class.value if c.evidence_class else 'unclassified-pending-review'}] "
            f"{c.text[:80]}"
            for c in result.claims
        ],
        "",
        f"5. CALIBRATION AUDIT (healthy cycle): "
        f"{'CLEAN' if result.audit.clean else 'OFFENDERS'} "
        f"- {result.audit.by_kind()}; offenders={len(result.audit.offenders)}",
        "   every evidence-backed parameter rests on the calibration source C1 (R2) only.",
    ]
    return "\n".join(lines)
