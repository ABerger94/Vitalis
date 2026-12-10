# Evidence ingestion, claim proposal, and calibration (milestone A7)

This describes how outside data enters Vitalis, how it becomes a *proposed* claim, and
how model parameters are fitted — with the provenance that each step records. The design
rule above everything else: **automated ingestion never produces a trusted claim.** It
proposes; a human reviewer (the A1 review records) decides.

The code lives in `src/vitalis/evidence/`. Everything runs offline against recorded
fixtures so the test suite and CI never touch the network; the same code paths run live
through the agent HTTPS proxy when given a live transport.

## 1. What a source carries

Every ingested item records where it came from and what was done to it, so raw,
normalized, and derived data stay distinguishable.

- `SourceProvenance` (`provenance.py`) — database, accession, URL, retrieval time, the
  SHA-256 and byte length of the *raw* payload, the licence as the source stated it
  (`None` means not stated, recorded as such — never guessed), and who retrieved it.
- `DataLayer` — `raw` | `normalized` | `derived`. A record names its layer and keeps the
  hash of the raw bytes it came from, so you can always trace a normalized record back to
  the exact bytes fetched.
- `Transformation` — an ordered step log (`step`, `detail`, `at`). Normalization appends
  to it; nothing is mutated silently.

## 2. Ingestion (`ingestion.py`)

A small `Transport` protocol has one method, `get(url) -> bytes`. Two implementations:

- `UrllibTransport` — live fetch. It honours `HTTPS_PROXY` and the proxy CA bundle
  (`REQUESTS_CA_BUNDLE` / `SSL_CERT_FILE`), sends a generic `User-Agent` (never any
  personal data), and refuses any non-`https://` URL before opening the connection.
- `RecordingTransport` — a fixed `{url: bytes}` map for tests and replay. It records which
  URLs were requested so a test can assert the pipeline fetched what it claimed to.

`fetch_europepmc(pmid)` and `fetch_geo_series(uid)` return a `RawFetch` (URL, raw bytes,
retrieval time, and the SHA-256 of the bytes). The URL builders (`europepmc_url`,
`geo_series_url`) are deterministic so a fixture key matches the live URL exactly.

## 3. Normalization (`normalization.py`)

- `normalize_europepmc(fetch, *, retrieved_by) -> EvidenceRecord`. The record gets a
  `BibliographicVerification` whose `verified_by` is
  `"automated ingestion (bibliographic identity only)"`. This asserts only that the
  identifiers (PMID / DOI / PMCID) existed as fetched. **It makes no claim about what the
  paper supports** — `supported_claims` is left empty; those come from review.
- `normalize_geo(fetch, *, retrieved_by) -> DatasetRecord`. Series *metadata* (accession,
  title, platform, sample count, organism, submission date) mapped from the GEO esummary.
  Layer is `normalized`; the raw payload hash is kept. The record carries its
  normalization method, transformation history, and a missing-data policy, and it records
  no expression matrix — only metadata is ingested at this milestone, and the record says
  so in its `units` field.

## 4. Dataset registry (`datasets.py`)

`DatasetRegistry` holds dataset records under a deterministic `dataset_id` (derived via
`stable_id` from database + accession + layer). Registration is idempotent: re-registering
the identical record is a no-op, but registering a *different* record under the same id
raises `DatasetConflict`. Conflicting evidence is preserved, never overwritten —
`add_version` keeps distinct versions side by side.

## 5. Claim proposal (`claims.py`) — the hard rule

`propose_claims(record, *, abstract=None)` emits `ProposedClaim` objects. Every one starts
at `ClaimStatus.PROPOSED`. A claim's `note` states in words that trust requires human
review (A1). **No path in this module produces an accepted claim**; `ACCEPTED` /
`REJECTED` are set only by the review layer.

The eight evidence classes stay distinct (`EvidenceClass`): established human, human
observational, human experimental, animal model, in-vitro, organoid, computational
inference, speculative hypothesis. `classify()` **requires** an evidence context and
**never returns `ESTABLISHED_HUMAN`** — "established in humans" is a human judgment, not
something ingestion can assign. When a record carries no context and is not flagged
speculative, a proposed claim is left *unclassified* (`evidence_class is None`), surfaced
as `unclassified-pending-review`. Repetition across papers never promotes a claim:
proposing the same claim twice yields two proposals, never a stronger status.

## 6. Quality control (`quality.py`)

`qc_dataset(record)` runs nine checks over a normalized dataset record: stable id,
source accession, source URL, raw hash present, licence recorded (even if "not stated"),
data layer set, normalization method present, a non-empty transformation history, and a
stated missing-data policy. The `QualityReport` lists each check and whether it passed.

## 7. Calibration (`calibration.py`)

`fit_parameter(predict, target, *, bounds)` fits one parameter against **one calibration
target** using a bounded scalar minimizer. It returns a `FitResult` whose `.provenance()`
builds a `ParameterSource` carrying a `CalibrationProvenance` (method, dataset id, fit
time, and a `value_low`/`value_high` **range**). Uncertainty is a range, from the local
slope of the objective — never a point value pretending to be exact; a flat or non-finite
slope widens the range to the whole bound (the parameter is unidentifiable from this
target).

`audit_parameter_sources(model, *, calibration_evidence_ids)` proves the exit gate. It
classifies every parameter source as an assumption, a calibrated value, or plain evidence,
and checks that each evidence-backed or calibrated parameter cites **only** ids inside the
frozen calibration set. Assumptions are always within the set (they use no data). A clean
report means the healthy-model calibration used only calibration-set targets; an
offender means a parameter leaned on something outside it (for example a held-out target,
which must stay held out). This is the mechanical guard behind the findings-note lesson:
**do not tune to a target and then cite it as validation.**

## 8. End-to-end demo (`demo.py`)

`run_pipeline_demo()` and `format_demo()` run the whole chain on one real published
dataset and print it. The CLI:

```
python -m vitalis evidence-demo --offline --fixtures tests/data/evidence
```

(omit `--offline` to fetch live through the proxy). The demo dataset is **GSE66664** —
dermal-papilla transcriptomes from balding vs non-balding scalp (NCBI GEO), with its
linked publication (PMID 27060448, *J Invest Dermatol* 2016; DOI
10.1016/j.jid.2016.03.032). The run shows: the dataset with full provenance → the
bibliographically verified publication → QC pass (9 checks) → one claim at status
PROPOSED, unclassified pending review → a CLEAN calibration audit of the healthy cycle.
See references R34.

## What this milestone deliberately does **not** do

- It does not ingest expression matrices or compute derived quantities — GEO ingestion is
  metadata only (the record says so). The `derived` layer exists in the schema for later
  milestones.
- It does not assess whether a paper supports a mechanism. Bibliographic verification is
  identity only.
- It does not accept, promote, or execute any claim. That is review (A1), always.
