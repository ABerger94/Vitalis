"""Normalize raw ingested payloads into domain records (milestone A7).

Each normalizer turns the raw bytes from a source into a typed record, recording the
source provenance (url, hash, licence, time) and the transformation history. Raw and
normalized data stay distinguishable: the :class:`DatasetRecord` carries its layer and
the hash of the raw payload it came from.

A normalized publication becomes an :class:`EvidenceRecord` with a
:class:`BibliographicVerification` (the identifiers existed as fetched). This is *not* a
claim assessment: whether the paper supports a mechanism is decided by human review (A1).
"""

from __future__ import annotations

from datetime import UTC, datetime
from typing import Any

from vitalis.domain.evidence import (
    BibliographicVerification,
    EvidenceRecord,
    EvidenceType,
    PublicationKind,
)
from vitalis.domain.identifiers import stable_id
from vitalis.evidence.datasets import DatasetRecord, dataset_id
from vitalis.evidence.ingestion import RawFetch
from vitalis.evidence.provenance import DataLayer, SourceProvenance, Transformation

#: Who ran the automated bibliographic check (identity only, not a claim review).
_AUTO_VERIFIER = "automated ingestion (bibliographic identity only)"


def _first(result_list: list[dict[str, Any]]) -> dict[str, Any]:
    if not result_list:
        raise ValueError("empty Europe PMC result list")
    return result_list[0]


def normalize_europepmc(fetch: RawFetch, *, retrieved_by: str) -> EvidenceRecord:
    """Raw Europe PMC core JSON -> an :class:`EvidenceRecord` with verification.

    The licence is recorded as the source states it (``None`` means not stated); the
    evidence type is ``published_research`` and the publication kind is read from the
    Europe PMC publication types. No claim is asserted here."""
    payload = fetch.json()
    assert isinstance(payload, dict)
    rec = _first(payload.get("resultList", {}).get("result", []))
    pmid = rec.get("pmid")
    doi = rec.get("doi")
    pmcid = rec.get("pmcid")
    if not (pmid or doi or pmcid):
        raise ValueError("Europe PMC record has no usable identifier")
    year = int(rec["pubYear"]) if rec.get("pubYear") else None
    authors = [
        a.strip() for a in (rec.get("authorString") or "").rstrip(".").split(",") if a.strip()
    ]
    pub_types = {t.lower() for t in rec.get("pubTypeList", {}).get("pubType", [])}
    kind = PublicationKind.REVIEW if "review" in pub_types else PublicationKind.PRIMARY
    licence = rec.get("license")  # often None from Europe PMC; recorded as-is
    # The source provenance for a publication is carried on the EvidenceRecord itself
    # (source_url, source_identifier, license, imported_at, verification); the automated
    # retriever is recorded via the bibliographic verification below.
    _ = retrieved_by
    return EvidenceRecord(
        id=stable_id(f"evidence:europepmc:{pmid or doi or pmcid}"),
        evidence_type=EvidenceType.PUBLISHED_RESEARCH,
        title=rec.get("title"),
        authors=authors,
        publication_year=year,
        source_identifier=f"doi:{doi}" if doi else (f"pmid:{pmid}" if pmid else f"pmcid:{pmcid}"),
        source_url=f"https://doi.org/{doi}" if doi else fetch.url,
        supported_claims=[],  # claims are proposed separately and reviewed by a human
        limitations=["Imported by automated ingestion; abstract/metadata only"],
        license=licence,
        imported_at=fetch.retrieved_at,
        publication_kind=kind,
        verification=BibliographicVerification(
            database="europe_pmc",
            verified_by=_AUTO_VERIFIER,
            verified_at=fetch.retrieved_at,
            doi=doi or None,
            pmid=str(pmid) if pmid else None,
            pmcid=pmcid or None,
        ),
    )


def _geo_record(payload: dict[str, Any]) -> dict[str, Any]:
    result = payload.get("result", {})
    uids = result.get("uids", [])
    if not uids:
        raise ValueError("GEO esummary has no uids")
    record = result[uids[0]]
    assert isinstance(record, dict)
    return record


def _parse_pdat(pdat: str | None) -> datetime | None:
    if not pdat:
        return None
    try:
        return datetime.strptime(pdat, "%Y/%m/%d").replace(tzinfo=UTC)
    except ValueError:
        return None


def normalize_geo(fetch: RawFetch, *, retrieved_by: str) -> DatasetRecord:
    """Raw NCBI GEO (gds) esummary JSON -> a normalized-metadata :class:`DatasetRecord`.

    This records the *dataset metadata* (series id, platform, sample count, organism,
    submission date), not the expression matrix. The layer is ``normalized`` because the
    fields are mapped from the raw payload; the raw payload's hash is kept so the two
    stay distinguishable."""
    payload = fetch.json()
    assert isinstance(payload, dict)
    rec = _geo_record(payload)
    accession = rec.get("accession") or ""
    if not accession:
        raise ValueError("GEO record has no accession")
    source = SourceProvenance(
        database="ncbi_geo",
        accession=accession,
        url=fetch.url,
        retrieved_at=fetch.retrieved_at,
        raw_sha256=fetch.sha256,
        raw_bytes=len(fetch.raw),
        license=None,  # GEO terms are open; recorded as unstated by this endpoint
        retrieved_by=retrieved_by,
    )
    n_samples = int(rec["n_samples"]) if str(rec.get("n_samples", "")).isdigit() else None
    submitted = _parse_pdat(rec.get("pdat"))
    transforms = (
        Transformation(step="parse_json", detail="NCBI eutils gds esummary", at=fetch.retrieved_at),
        Transformation(
            step="map_fields",
            detail="accession,title,taxon,gpl,n_samples,pdat -> DatasetRecord",
            at=fetch.retrieved_at,
        ),
    )
    return DatasetRecord(
        id=dataset_id("ncbi_geo", accession, DataLayer.NORMALIZED),
        title=rec.get("title") or accession,
        source=source,
        layer=DataLayer.NORMALIZED,
        units="series metadata only (no expression values ingested)",
        platform=f"GPL{rec['gpl']}" if rec.get("gpl") else None,
        sample_count=n_samples,
        normalization_method="field mapping from GEO esummary (no numeric normalization)",
        transformations=transforms,
        missing_data_policy="metadata record; any field absent from the esummary is left unset",
        fields=("accession", "title", "taxon", "platform", "sample_count", "submission_date"),
        notes=(
            f"organism={rec.get('taxon')}; "
            f"submitted={submitted.date().isoformat() if submitted else 'unknown'}; "
            f"linked PMIDs={','.join(rec.get('pubmedids', []))}"
        ),
    )
