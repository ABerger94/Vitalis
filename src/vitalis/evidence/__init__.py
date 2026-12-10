"""Evidence ingestion, normalization, claim proposal and quality control (milestone A7).

The pipeline turns real external sources (Europe PMC publications, NCBI GEO datasets)
into provenance-complete records, proposes candidate claims that stay untrusted until a
human review (A1), and runs quality control on datasets. See
``docs/research/alopecia/evidence-pipeline.md``.
"""

from vitalis.evidence.claims import (
    ClaimStatus,
    EvidenceClass,
    ProposedClaim,
    classify,
    propose_claims,
)
from vitalis.evidence.datasets import (
    DatasetConflict,
    DatasetRecord,
    DatasetRegistry,
    dataset_id,
)
from vitalis.evidence.ingestion import (
    RawFetch,
    RecordingTransport,
    Transport,
    UrllibTransport,
    fetch_europepmc,
    fetch_geo_series,
)
from vitalis.evidence.normalization import normalize_europepmc, normalize_geo
from vitalis.evidence.provenance import DataLayer, SourceProvenance, Transformation, sha256_hex
from vitalis.evidence.quality import QualityCheck, QualityReport, qc_dataset

__all__ = [
    "ClaimStatus",
    "DataLayer",
    "DatasetConflict",
    "DatasetRecord",
    "DatasetRegistry",
    "EvidenceClass",
    "ProposedClaim",
    "QualityCheck",
    "QualityReport",
    "RawFetch",
    "RecordingTransport",
    "SourceProvenance",
    "Transformation",
    "Transport",
    "UrllibTransport",
    "classify",
    "dataset_id",
    "fetch_europepmc",
    "fetch_geo_series",
    "normalize_europepmc",
    "normalize_geo",
    "propose_claims",
    "qc_dataset",
    "sha256_hex",
]
