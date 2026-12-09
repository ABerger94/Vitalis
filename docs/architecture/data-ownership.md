# Data ownership: which representation is authoritative

The spec (§13.2) requires that no scientific data be duplicated between JSON and SQLite
without a defined owner. Each data type has exactly one authoritative store. Any other
copy is an index that carries the owner's content hash, so drift is detected rather
than silently tolerated.

| Data | Authoritative store | Other copies | Integrity check |
|---|---|---|---|
| Project identity, format version | `project.json` | — | format/version check on open |
| Model content (graph, bindings, initial conditions, evidence) | `models/<id>/v<n>.json` | `models` table row (id, version, name, **content_hash**, path) | hash recomputed on every load |
| Experiment definition | `experiments/<id>/definition.json` | `experiments` table row (**config_hash**, parent) | hash recomputed on every load |
| Run record (seed, versions, solver, provenance, result hash) | `runs.record_json` in `project.db` | indexed columns for querying | Pydantic validation |
| Observation data | `experiments/<id>/results/<run>.parquet` | — | data hash in file metadata **and** in run record |
| Audit trail | `audit_log` table | — | append-only by convention |
| Run key (content key for reuse) | derived from the run record, its experiment, the software environment and a fingerprint of the simulation code | `run_keys` table (schema v3) | written only for runs the recording process simulated itself, from the start; a reuse still verifies the source's data hash |
| Observable values | derived from the observation data | `observable_cache` table (schema v3) | keyed by immutable run id, normalized spec and a fingerprint of the evaluating code; safe to delete |
| Review record (reviewer, level, scope pinned by component content hashes, composition, findings; revocations are records too) | `reviews/<id>.json` | `reviews` and `review_scope` tables (schema v4): document path and **document hash**, scope hashes for lookup | document hash checked on every load; never edited or deleted, only revoked |
| Review state of a run | snapshot in the run record (`review`), taken when the run is recorded | — | fixed; the current state is recomputed from review records whenever it is shown |

A **reused run** (`reused_from` set) has its own run record but shares the source run's
Parquet file. Its data hash is the source's and is verified on every load. The two cache
tables are indexes, never sources: deleting them loses no science. Observables are
recomputed on demand. A deleted run key only means that run is no longer offered for
reuse, because a key is never reconstructed for a result whose computing code cannot be
established.

Rules:

1. **Write order:** the document or Parquet file is written atomically (temp file →
   fsync → rename) *before* the database row that references it is inserted inside a
   transaction. A crash therefore leaves at worst an unreferenced file, never a dangling
   reference.
2. **Immutability:** a `(model id, version)` or experiment id can only ever map to one
   content hash. New content needs a new version, or a branch.
3. **Volatile fields** (`created_at`, `updated_at`, `imported_at`) are excluded from
   content hashes. Hashes identify scientific content, not edit times.
