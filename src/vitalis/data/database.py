"""SQLite project database: the authoritative index of models, experiments and runs.

Ownership (see docs/architecture/data-ownership.md):
* model JSON documents own model content; this DB indexes them with their hash;
* experiment JSON documents own definitions; this DB indexes them with their hash;
* this DB owns run records (``record_json``) and the audit log;
* Parquet files own observation data; run records hold their data hash.
"""

from __future__ import annotations

import sqlite3
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

from vitalis.domain.identifiers import utc_now

SCHEMA_VERSION = 4

_SCHEMA = """
CREATE TABLE IF NOT EXISTS models (
    id TEXT NOT NULL,
    version INTEGER NOT NULL,
    name TEXT NOT NULL,
    content_hash TEXT NOT NULL,
    document_path TEXT NOT NULL,
    created_at TEXT NOT NULL,
    PRIMARY KEY (id, version)
);
CREATE TABLE IF NOT EXISTS experiments (
    id TEXT PRIMARY KEY,
    name TEXT NOT NULL,
    model_id TEXT NOT NULL,
    model_version INTEGER NOT NULL,
    config_hash TEXT NOT NULL,
    parent_id TEXT REFERENCES experiments(id),
    definition_path TEXT NOT NULL,
    created_at TEXT NOT NULL,
    FOREIGN KEY (model_id, model_version) REFERENCES models(id, version)
);
CREATE TABLE IF NOT EXISTS runs (
    id TEXT PRIMARY KEY,
    experiment_id TEXT NOT NULL REFERENCES experiments(id),
    condition TEXT NOT NULL,
    replicate INTEGER NOT NULL,
    seed TEXT NOT NULL,
    status TEXT NOT NULL,
    result_hash TEXT NOT NULL,
    result_path TEXT,
    record_json TEXT NOT NULL,
    started_at TEXT NOT NULL,
    finished_at TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS runs_by_experiment ON runs(experiment_id);
CREATE TABLE IF NOT EXISTS audit_log (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    at TEXT NOT NULL,
    action TEXT NOT NULL,
    subject TEXT,
    detail TEXT
);
"""

#: Schema v2 (Sprint 8): caches; schema v3 changes their keys, not their layout. Both
#: are derived data that can be rebuilt from run records and result files; deleting them
#: loses nothing.
#: * run_keys: each completed run's run key (see ExperimentDefinition.run_key), so an
#:   identical simulation can be reused instead of executed again;
#: * observable_cache: observable values computed from stored results.
_SCHEMA_V2 = """
CREATE TABLE IF NOT EXISTS run_keys (
    run_id TEXT PRIMARY KEY REFERENCES runs(id),
    run_key TEXT NOT NULL
);
CREATE INDEX IF NOT EXISTS run_keys_key ON run_keys(run_key);
CREATE TABLE IF NOT EXISTS observable_cache (
    run_id TEXT NOT NULL REFERENCES runs(id),
    observable TEXT NOT NULL,
    value REAL,
    PRIMARY KEY (run_id, observable)
);
"""


#: Schema v4 (Sprint A1): an index of review records. The documents under
#: ``reviews/<id>.json`` are authoritative; ``document_hash`` detects tampering.
_SCHEMA_V4 = """
CREATE TABLE IF NOT EXISTS reviews (
    id TEXT PRIMARY KEY,
    model_id TEXT NOT NULL,
    model_version INTEGER NOT NULL,
    level TEXT NOT NULL,
    revokes TEXT REFERENCES reviews(id),
    document_path TEXT NOT NULL,
    document_hash TEXT NOT NULL,
    recorded_at TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS review_scope (
    review_id TEXT NOT NULL REFERENCES reviews(id),
    component_kind TEXT NOT NULL,
    component_id TEXT NOT NULL,
    content_hash TEXT NOT NULL,
    PRIMARY KEY (review_id, component_kind, component_id)
);
CREATE INDEX IF NOT EXISTS review_scope_hash ON review_scope(content_hash);
"""


class ProjectDatabase:
    def __init__(self, path: Path) -> None:
        self.path = path
        self._conn = sqlite3.connect(path, isolation_level=None)  # explicit transactions
        self._conn.row_factory = sqlite3.Row
        self._conn.execute("PRAGMA foreign_keys = ON")
        self._conn.execute("PRAGMA journal_mode = WAL")
        self._migrate()

    def _migrate(self) -> None:
        version = self._conn.execute("PRAGMA user_version").fetchone()[0]
        if version > SCHEMA_VERSION:
            raise RuntimeError(
                f"project database schema v{version} is newer than this VITALIS (v{SCHEMA_VERSION})"
            )
        if version < 1:
            self._conn.executescript(f"BEGIN;{_SCHEMA}COMMIT;")
        if version < 2:
            self._conn.executescript(f"BEGIN;{_SCHEMA_V2}COMMIT;")
        if version == 2:
            # v3: run keys include the environment and a fingerprint of the simulation code,
            # and cached observables the evaluating code. Keys and values from v2 cannot be
            # vouched for, so they are dropped (the runs themselves are untouched).
            self._conn.executescript(
                "BEGIN;DELETE FROM run_keys;DELETE FROM observable_cache;COMMIT;"
            )
        if version < 4:
            self._conn.executescript(f"BEGIN;{_SCHEMA_V4}COMMIT;")
        if version < SCHEMA_VERSION:
            self._conn.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")

    @contextmanager
    def transaction(self) -> Iterator[sqlite3.Connection]:
        self._conn.execute("BEGIN")
        try:
            yield self._conn
        except BaseException:
            self._conn.execute("ROLLBACK")
            raise
        self._conn.execute("COMMIT")

    def query(self, sql: str, params: tuple[object, ...] = ()) -> list[sqlite3.Row]:
        return list(self._conn.execute(sql, params))

    def audit(self, conn: sqlite3.Connection, action: str, subject: str, detail: str = "") -> None:
        conn.execute(
            "INSERT INTO audit_log(at, action, subject, detail) VALUES (?, ?, ?, ?)",
            (utc_now().isoformat(), action, subject, detail),
        )

    def integrity_ok(self) -> bool:
        return bool(self._conn.execute("PRAGMA integrity_check").fetchone()[0] == "ok")

    def close(self) -> None:
        self._conn.close()
