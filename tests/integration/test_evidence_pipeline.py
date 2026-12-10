"""End-to-end evidence-pipeline test (milestone A7 exit gate).

One real published dataset (GEO GSE66664, dermal-papilla transcriptomes from balding and
non-balding scalp) and its publication (JID 2016) flow through the whole pipeline on
recorded fixtures (no network): ingest -> normalize -> register -> quality control ->
claim proposal -> review state, with full provenance. The hard rule is enforced:
automated extraction only *proposes* claims; nothing is trusted without human review.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from vitalis.evidence import (
    ClaimStatus,
    DataLayer,
    DatasetConflict,
    DatasetRegistry,
    normalize_europepmc,
    normalize_geo,
    propose_claims,
    qc_dataset,
)
from vitalis.evidence.demo import GEO_UID, PUBLICATION_PMID, run_pipeline_demo
from vitalis.evidence.ingestion import (
    RecordingTransport,
    europepmc_url,
    fetch_europepmc,
    fetch_geo_series,
    geo_series_url,
)

pytestmark = pytest.mark.integration
FIXTURES = Path(__file__).resolve().parents[1] / "data" / "evidence"


def _transport() -> RecordingTransport:
    return RecordingTransport(
        {
            geo_series_url(GEO_UID): (FIXTURES / "geo_gse66664.json").read_bytes(),
            europepmc_url(PUBLICATION_PMID): (
                FIXTURES / f"europepmc_{PUBLICATION_PMID}.json"
            ).read_bytes(),
        }
    )


def test_geo_dataset_normalizes_with_full_provenance() -> None:
    ds = normalize_geo(fetch_geo_series(GEO_UID, transport=_transport()), retrieved_by="test")
    assert ds.source.accession == "GSE66664"
    assert ds.source.database == "ncbi_geo"
    assert len(ds.source.raw_sha256) == 64  # hash of the exact bytes received
    assert ds.source.url.startswith("https://")
    assert ds.layer is DataLayer.NORMALIZED  # raw vs normalized distinguishable
    assert ds.platform == "GPL10558"
    assert ds.sample_count == 140
    assert ds.normalization_method and ds.missing_data_policy
    assert ds.transformations  # transformation history present


def test_publication_normalizes_and_is_bibliographically_verified() -> None:
    ev = normalize_europepmc(
        fetch_europepmc(PUBLICATION_PMID, transport=_transport()), retrieved_by="test"
    )
    assert ev.verification is not None
    assert ev.verification.pmid == PUBLICATION_PMID
    assert ev.verification.doi == "10.1016/j.jid.2016.03.032"
    assert ev.publication_year == 2016
    assert not ev.needs_verification  # has a bibliographic record
    assert ev.supported_claims == []  # verification is not claim assessment


def test_registry_is_idempotent_and_refuses_silent_overwrite() -> None:
    ds = normalize_geo(fetch_geo_series(GEO_UID, transport=_transport()), retrieved_by="test")
    reg = DatasetRegistry()
    reg.register(ds)
    reg.register(ds)  # idempotent
    assert len(reg) == 1
    # a different record under the same id is refused (conflict preserved, not overwritten)
    mutated = ds.model_copy(update={"title": "tampered"})
    with pytest.raises(DatasetConflict):
        reg.register(mutated)
    assert reg.get(ds.id).title == ds.title
    # an explicit new version is kept alongside
    reg.add_version(mutated, version="2")
    assert len(reg) == 2


def test_quality_control_passes_on_the_real_dataset() -> None:
    ds = normalize_geo(fetch_geo_series(GEO_UID, transport=_transport()), retrieved_by="test")
    report = qc_dataset(ds)
    assert report.passed, [c.name for c in report.failures]
    names = {c.name for c in report.checks}
    assert {"stable_id", "raw_hash", "normalization_method", "missing_data_policy"} <= names


def test_claims_are_only_proposed_and_never_auto_trusted() -> None:
    ev = normalize_europepmc(
        fetch_europepmc(PUBLICATION_PMID, transport=_transport()), retrieved_by="test"
    )
    claims = propose_claims(ev)
    assert claims
    for c in claims:
        assert c.status is ClaimStatus.PROPOSED  # never ACCEPTED by automation
        assert "human review" in c.note.lower()
    # the publication carried no machine-readable context, so the class is left for review
    assert claims[0].evidence_class is None


def test_repetition_across_papers_does_not_promote_a_claim() -> None:
    ev = normalize_europepmc(
        fetch_europepmc(PUBLICATION_PMID, transport=_transport()), retrieved_by="test"
    )
    first = propose_claims(ev)
    again = propose_claims(ev)  # the "same" finding ingested a second time
    # deterministic ids and still PROPOSED - no auto-promotion from repetition
    assert [c.id for c in first] == [c.id for c in again]
    assert all(c.status is ClaimStatus.PROPOSED for c in (*first, *again))


def test_full_pipeline_demo_runs_offline_end_to_end() -> None:
    result = run_pipeline_demo(transport=_transport(), retrieved_by="test")
    assert result.dataset.source.accession == "GSE66664"
    assert result.publication.verification is not None
    assert result.quality.passed
    assert result.claims and all(c.status is ClaimStatus.PROPOSED for c in result.claims)
    assert result.audit.clean  # healthy model calibrated on the calibration set only
    assert result.registry_size == 1
