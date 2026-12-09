"""Project manager: the on-disk home of models, experiments and results.

Layout::

    <project>/
      project.json                         project identity and format version
      project.db                           SQLite index, run records, audit log
      models/<model_id>/v<version>.json    authoritative model documents
      experiments/<experiment_id>/definition.json
      experiments/<experiment_id>/results/<run_id>.parquet
      logs/

Finalized records are immutable: saving different content under an existing model
version or experiment id is refused.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable
from pathlib import Path
from typing import Any
from uuid import UUID

from vitalis import __version__
from vitalis.application.experiments import (
    ExperimentDefinition,
    ReproductionReport,
    RunOutcome,
    RunRecord,
    execute_run,
    mechanism_records,
    reproduce_run,
    run_experiment,
)
from vitalis.application.model_diff import ModelDiff, diff_models
from vitalis.application.reviews import review_problems, status_of
from vitalis.data.atomic import atomic_write_text
from vitalis.data.database import ProjectDatabase
from vitalis.data.results_store import read_result, write_result
from vitalis.domain.identifiers import new_id, utc_now
from vitalis.domain.mechanisms.registry import MechanismRegistry, default_registry
from vitalis.domain.model import ModelDefinition
from vitalis.domain.provenance import (
    SoftwareEnvironment,
    observable_code_fingerprint,
    simulation_code_fingerprint,
)
from vitalis.domain.review import (
    Reviewer,
    ReviewLevel,
    ReviewRecord,
    ReviewStatus,
    RunReview,
)
from vitalis.graph.serialization import canonical_json
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.engine import RunControl
from vitalis.simulation.results import SimulationResult

PROJECT_FORMAT = "vitalis-project"
PROJECT_FORMAT_VERSION = 1


class ProjectError(RuntimeError):
    pass


class ImmutableRecordError(ProjectError):
    pass


class ReviewRefusedError(ProjectError):
    """A review record that may not be accepted; ``problems`` lists every reason."""

    def __init__(self, problems: list[str]) -> None:
        self.problems = problems
        super().__init__("review refused:\n  " + "\n  ".join(problems))


def _pretty(doc: Any) -> str:
    return json.dumps(json.loads(canonical_json(doc)), indent=2, sort_keys=True) + "\n"


class Project:
    def __init__(self, root: Path, manifest: dict[str, Any], registry: MechanismRegistry) -> None:
        self.root = root
        self.manifest = manifest
        self.registry = registry
        self.db = ProjectDatabase(root / "project.db")
        self._review_cache: dict[tuple[UUID, int], RunReview] = {}
        if not self.db.integrity_ok():
            raise ProjectError(f"project database at {root} failed its integrity check")

    # -- lifecycle -------------------------------------------------------------------------
    @classmethod
    def create(
        cls, root: Path | str, name: str, registry: MechanismRegistry | None = None
    ) -> Project:
        root = Path(root)
        if (root / "project.json").exists():
            raise ProjectError(f"a project already exists at {root}")
        root.mkdir(parents=True, exist_ok=True)
        for sub in ("models", "experiments", "datasets", "evidence", "assets", "exports", "logs"):
            (root / sub).mkdir(exist_ok=True)
        manifest = {
            "format": PROJECT_FORMAT,
            "format_version": PROJECT_FORMAT_VERSION,
            "id": str(new_id()),
            "name": name,
            "created_at": utc_now().isoformat(),
            "created_with": __version__,
        }
        atomic_write_text(root / "project.json", _pretty(manifest))
        return cls(root, manifest, registry or default_registry())

    @classmethod
    def open(cls, root: Path | str, registry: MechanismRegistry | None = None) -> Project:
        root = Path(root)
        try:
            manifest = json.loads((root / "project.json").read_text())
        except FileNotFoundError:
            raise ProjectError(f"no VITALIS project at {root}") from None
        if manifest.get("format") != PROJECT_FORMAT:
            raise ProjectError(f"{root} is not a VITALIS project")
        if manifest.get("format_version", 0) > PROJECT_FORMAT_VERSION:
            raise ProjectError("project was created by a newer VITALIS format")
        return cls(root, manifest, registry or default_registry())

    def close(self) -> None:
        self.db.close()

    def __enter__(self) -> Project:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    @property
    def id(self) -> UUID:
        return UUID(self.manifest["id"])

    @property
    def name(self) -> str:
        return str(self.manifest["name"])

    # -- models ----------------------------------------------------------------------------
    def save_model(self, model: ModelDefinition) -> Path:
        rel = Path("models") / str(model.id) / f"v{model.version}.json"
        digest = model.content_hash()
        rows = self.db.query(
            "SELECT content_hash FROM models WHERE id=? AND version=?",
            (str(model.id), model.version),
        )
        if rows:
            if rows[0]["content_hash"] != digest:
                raise ImmutableRecordError(
                    f"model {model.name} v{model.version} is already saved with different "
                    "content; increment the model version"
                )
            return self.root / rel
        atomic_write_text(self.root / rel, _pretty(model.to_document()))
        with self.db.transaction() as conn:
            conn.execute(
                "INSERT INTO models(id, version, name, content_hash, document_path, created_at) "
                "VALUES (?, ?, ?, ?, ?, ?)",
                (
                    str(model.id),
                    model.version,
                    model.name,
                    digest,
                    rel.as_posix(),
                    utc_now().isoformat(),
                ),
            )
            self.db.audit(conn, "model.saved", f"{model.id}@{model.version}", digest)
        return self.root / rel

    def load_model(self, model_id: UUID | str, version: int | None = None) -> ModelDefinition:
        sql = "SELECT * FROM models WHERE id=?"
        params: tuple[object, ...] = (str(model_id),)
        if version is not None:
            sql += " AND version=?"
            params += (version,)
        rows = self.db.query(sql + " ORDER BY version DESC LIMIT 1", params)
        if not rows:
            raise ProjectError(f"model {model_id} v{version or 'latest'} not found")
        model = ModelDefinition.from_document(
            json.loads((self.root / rows[0]["document_path"]).read_text())
        )
        if model.content_hash() != rows[0]["content_hash"]:
            raise ProjectError(f"model document for {model_id} does not match its recorded hash")
        return model

    def list_models(self) -> list[dict[str, Any]]:
        return [dict(r) for r in self.db.query("SELECT * FROM models ORDER BY name, version")]

    # -- scientific review (spec: alopecia extension v1.1, §3) ---------------------------
    def add_review(self, record: ReviewRecord) -> Path:
        """Store a review record after checking it against the model version it names.

        Refused (``ReviewRefusedError``, listing every reason) when a scoped component is
        missing or has changed, when the level's preconditions do not hold, or, for a
        revocation, when the revoked review does not exist or is already revoked."""
        if self.db.query("SELECT 1 FROM reviews WHERE id=?", (str(record.id),)):
            raise ImmutableRecordError(f"review {record.id} already exists")
        if record.revokes is not None:
            target = self.db.query("SELECT id FROM reviews WHERE id=?", (str(record.revokes),))
            if not target:
                raise ReviewRefusedError([f"there is no review {record.revokes} to revoke"])
            if self.db.query("SELECT 1 FROM reviews WHERE revokes=?", (str(record.revokes),)):
                raise ReviewRefusedError([f"review {record.revokes} is already revoked"])
        else:
            model = self.load_model(record.model_id, record.model_version)
            problems = review_problems(record, model, self.registry)
            if problems:
                raise ReviewRefusedError(problems)
        rel = Path("reviews") / f"{record.id}.json"
        text = _pretty(record.model_dump(mode="json"))
        atomic_write_text(self.root / rel, text)
        with self.db.transaction() as conn:
            conn.execute(
                "INSERT INTO reviews(id, model_id, model_version, level, revokes, "
                "document_path, document_hash, recorded_at) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    str(record.id),
                    str(record.model_id),
                    record.model_version,
                    record.level.value,
                    str(record.revokes) if record.revokes else None,
                    rel.as_posix(),
                    hashlib.sha256(text.encode()).hexdigest(),
                    utc_now().isoformat(),
                ),
            )
            conn.executemany(
                "INSERT INTO review_scope(review_id, component_kind, component_id, "
                "content_hash) VALUES (?, ?, ?, ?)",
                [
                    (str(record.id), i.kind.value, str(i.component_id), i.content_hash)
                    for i in record.scope
                ],
            )
            detail = (
                f"revokes {record.revokes}"
                if record.revokes
                else f"{record.level.value} by {record.reviewer.name} "
                f"({record.reviewer.kind.value}); {len(record.scope)} component(s)"
                + ("; composition" if record.composition else "")
            )
            self.db.audit(conn, "review.recorded", str(record.id), detail)
        self._review_cache.clear()
        return self.root / rel

    def revoke_review(self, review_id: UUID | str, reason: str, reviewer: Reviewer) -> Path:
        original = self.load_review(review_id)
        return self.add_review(
            ReviewRecord(
                model_id=original.model_id,
                model_version=original.model_version,
                reviewer=reviewer,
                level=ReviewLevel.UNREVIEWED,
                revokes=original.id,
                findings=(reason,),
            )
        )

    def load_review(self, review_id: UUID | str) -> ReviewRecord:
        rows = self.db.query("SELECT * FROM reviews WHERE id=?", (str(review_id),))
        if not rows:
            raise ProjectError(f"review {review_id} not found")
        text = (self.root / rows[0]["document_path"]).read_text()
        if hashlib.sha256(text.encode()).hexdigest() != rows[0]["document_hash"]:
            raise ProjectError(f"review {review_id} document does not match its recorded hash")
        return ReviewRecord.model_validate_json(text)

    def list_reviews(self) -> list[ReviewRecord]:
        """Every review record (revocations included), oldest first."""
        rows = self.db.query("SELECT id FROM reviews ORDER BY recorded_at, id")
        return [self.load_review(r["id"]) for r in rows]

    def active_reviews(self) -> list[ReviewRecord]:
        """Review records that are not revocations and have not been revoked."""
        records = self.list_reviews()
        revoked = {r.revokes for r in records if r.revokes is not None}
        return [r for r in records if r.revokes is None and r.id not in revoked]

    def review_status(self, model: ModelDefinition) -> ReviewStatus:
        return status_of(model, self.active_reviews())

    def _run_review(self, model_id: UUID, model_version: int) -> RunReview | None:
        key = (model_id, model_version)
        if key not in self._review_cache:
            try:
                model = self.load_model(model_id, model_version)
            except ProjectError:
                return None
            self._review_cache[key] = RunReview.from_status(self.review_status(model))
        return self._review_cache[key]

    # -- experiments -----------------------------------------------------------------------
    def _experiment_dir(self, experiment_id: UUID | str) -> Path:
        return self.root / "experiments" / str(experiment_id)

    def save_experiment(self, definition: ExperimentDefinition) -> Path:
        model = self.load_model(definition.model_id, definition.model_version)
        if model.content_hash() != definition.model_hash:
            raise ProjectError("experiment's model hash does not match the saved model")
        rel = Path("experiments") / str(definition.id) / "definition.json"
        digest = definition.config_hash()
        rows = self.db.query(
            "SELECT config_hash FROM experiments WHERE id=?", (str(definition.id),)
        )
        if rows:
            if rows[0]["config_hash"] != digest:
                raise ImmutableRecordError(
                    "experiment definitions are immutable; use branch() to create a variation"
                )
            return self.root / rel
        atomic_write_text(self.root / rel, _pretty(definition.model_dump(mode="json")))
        with self.db.transaction() as conn:
            conn.execute(
                "INSERT INTO experiments(id, name, model_id, model_version, config_hash, "
                "parent_id, definition_path, created_at) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    str(definition.id),
                    definition.name,
                    str(definition.model_id),
                    definition.model_version,
                    digest,
                    str(definition.parent_experiment_id)
                    if definition.parent_experiment_id
                    else None,
                    rel.as_posix(),
                    definition.created_at.isoformat(),
                ),
            )
            self.db.audit(conn, "experiment.saved", str(definition.id), digest)
        return self.root / rel

    def load_experiment(self, experiment_id: UUID | str) -> ExperimentDefinition:
        rows = self.db.query("SELECT * FROM experiments WHERE id=?", (str(experiment_id),))
        if not rows:
            raise ProjectError(f"experiment {experiment_id} not found")
        definition = ExperimentDefinition.model_validate_json(
            (self.root / rows[0]["definition_path"]).read_text()
        )
        if definition.config_hash() != rows[0]["config_hash"]:
            raise ProjectError(f"experiment {experiment_id} definition does not match its hash")
        return definition

    def list_experiments(self) -> list[dict[str, Any]]:
        return [dict(r) for r in self.db.query("SELECT * FROM experiments ORDER BY created_at")]

    def record_outcome(self, definition: ExperimentDefinition, outcome: RunOutcome) -> RunOutcome:
        """Persist one run: Parquet first (atomic), then the run record in a transaction.

        A reused run (``record.reused_from`` set) shares its source's result file, which
        is immutable, instead of writing a copy."""
        if outcome.record.reused_from is not None and outcome.record.result_path:
            r = outcome.record
        else:
            rel = (
                Path("experiments")
                / str(definition.id)
                / "results"
                / f"{outcome.record.id}.parquet"
            )
            write_result(self.root / rel, outcome.result)
            r = outcome.record.model_copy(update={"result_path": rel.as_posix()})
        r = r.model_copy(update={"review": self._run_review(r.model_id, r.model_version)})
        with self.db.transaction() as conn:
            conn.execute(
                "INSERT INTO runs(id, experiment_id, condition, replicate, seed, status, "
                "result_hash, result_path, record_json, started_at, finished_at) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                (
                    str(r.id),
                    str(r.experiment_id),
                    r.condition,
                    r.replicate,
                    str(r.seed),
                    r.status,
                    r.result_hash,
                    r.result_path,
                    r.model_dump_json(),
                    r.started_at.isoformat(),
                    r.finished_at.isoformat(),
                ),
            )
            key = self._key_for_recording(definition, r)
            if key is not None:
                conn.execute(
                    "INSERT INTO run_keys(run_id, run_key) VALUES (?, ?)", (str(r.id), key)
                )
            detail = f"{r.condition}#{r.replicate} {r.status}"
            if r.reused_from is not None:
                detail += f" (reused from {r.reused_from})"
            self.db.audit(conn, "run.recorded", str(r.id), detail)
        return RunOutcome(record=r, result=outcome.result)

    # -- reuse of identical runs ---------------------------------------------------------
    def _key_for_recording(self, definition: ExperimentDefinition, r: RunRecord) -> str | None:
        """The run key to index ``r`` under, or None if it must never be reused.

        Only results this process can vouch for are indexed: a run just simulated here, from
        the start, by the current code (a run completed from a checkpoint may have been
        partly computed by other code), or a reuse, which inherits its source's key.
        """
        if r.status != "completed":
            return None
        if r.reused_from is not None:
            rows = self.db.query(
                "SELECT run_key FROM run_keys WHERE run_id = ?", (str(r.reused_from),)
            )
            return str(rows[0]["run_key"]) if rows else None
        if r.resumed_from_s is not None or r.environment != SoftwareEnvironment.capture():
            return None
        return definition.run_key(
            r.condition,
            r.seed,
            r.mechanism_versions,
            r.environment,
            simulation_code_fingerprint(),
        )

    def find_reusable(
        self,
        definition: ExperimentDefinition,
        model: ModelDefinition,
        condition: str,
        replicate: int,
        seed: int,
    ) -> RunOutcome | None:
        """A record for (condition, replicate) of ``definition`` reusing an earlier completed
        run with the same run key, or None. Nothing is stored until it is recorded."""
        mechanisms = mechanism_records(model, self.registry)
        if mechanisms is None:
            return None
        key = definition.run_key(
            condition,
            seed,
            mechanisms,
            SoftwareEnvironment.capture(),
            simulation_code_fingerprint(),
        )
        rows = self.db.query(
            "SELECT r.id FROM run_keys k JOIN runs r ON r.id = k.run_id "
            "WHERE k.run_key = ? AND r.status = 'completed' ORDER BY r.finished_at LIMIT 1",
            (key,),
        )
        if not rows:
            return None
        source = self.get_run(rows[0]["id"])
        try:
            result = self.load_result(source.id)  # verifies the stored data hash
        except (ProjectError, OSError):
            return None
        now = utc_now()
        record = source.model_copy(
            update={
                "id": new_id(),
                "experiment_id": definition.id,
                "experiment_config_hash": definition.config_hash(),
                "condition": condition,
                "replicate": replicate,
                "seed": seed,
                "model_id": definition.model_id,
                "model_version": definition.model_version,
                "started_at": now,
                "finished_at": now,
                "wall_time_s": 0.0,
                "reused_from": source.reused_from or source.id,
            }
        )
        return RunOutcome(record=record, result=result)

    # -- cached observables --------------------------------------------------------------
    def observable_values(
        self, experiment_id: UUID | str, observable: str
    ) -> list[tuple[RunRecord, float]]:
        """``observable`` evaluated on every completed run of the experiment. Values are
        cached in the project database: runs are immutable, so a value never goes stale."""
        from vitalis.discovery.metrics import Observable

        obs = Observable.parse(observable)
        # keyed by the evaluating code too: a fix to an observable never serves old values
        spec = f"{obs}@{observable_code_fingerprint()[:16]}"
        records = [r for r in self.list_runs(experiment_id) if r.status == "completed"]
        cached = {
            row["run_id"]: row["value"]
            for row in self.db.query(
                "SELECT c.run_id, c.value FROM observable_cache c JOIN runs r ON r.id = c.run_id "
                "WHERE r.experiment_id = ? AND c.observable = ?",
                (str(experiment_id), spec),
            )
        }
        out, new = [], []
        for record in records:
            rid = str(record.id)
            if rid in cached:
                value = float("nan") if cached[rid] is None else float(cached[rid])
            else:
                value = obs.evaluate(self.load_result(record.id))
                new.append((rid, spec, None if value != value else value))
            out.append((record, value))
        if new:
            with self.db.transaction() as conn:
                conn.executemany(
                    "INSERT OR REPLACE INTO observable_cache(run_id, observable, value) "
                    "VALUES (?, ?, ?)",
                    new,
                )
        return out

    def run_experiment(
        self,
        experiment_id: UUID | str,
        *,
        workers: int = 1,
        only_missing: bool = False,
        reuse: bool = True,
    ) -> list[RunOutcome]:
        """Run every planned run (again), or only the missing ones.

        Each run is recorded as soon as it finishes. With ``reuse`` a run identical to an
        earlier completed one (same run key) is recorded as reusing it, not executed.
        """
        definition = self.load_experiment(experiment_id)
        plan = self.missing_runs(definition.id) if only_missing else definition.planned_runs()
        model = self.load_model(definition.model_id, definition.model_version)
        stored: list[RunOutcome] = []
        if reuse:
            to_run = []
            for condition, replicate, seed in plan:
                found = self.find_reusable(definition, model, condition, replicate, seed)
                if found is None:
                    to_run.append((condition, replicate, seed))
                else:
                    stored.append(self.record_outcome(definition, found))
            plan = to_run
        run_experiment(
            definition,
            model,
            self.registry,
            workers=workers,
            on_outcome=lambda o: stored.append(self.record_outcome(definition, o)),
            plan=plan,
        )
        return stored

    # -- checkpoints and resumable execution ---------------------------------------------
    def checkpoint_path(self, experiment_id: UUID | str, condition: str, replicate: int) -> Path:
        slug = "".join(ch if ch.isalnum() else "_" for ch in condition)[:40]
        digest = hashlib.sha1(condition.encode()).hexdigest()[:8]
        return (
            self._experiment_dir(experiment_id)
            / "checkpoints"
            / f"{slug}-{digest}-r{replicate}.json"
        )

    def missing_runs(self, experiment_id: UUID | str) -> list[tuple[str, int, int]]:
        """Planned runs without a recorded (completed or failed) run."""
        definition = self.load_experiment(experiment_id)
        done = {(r.condition, r.replicate) for r in self.list_runs(definition.id)}
        return [p for p in definition.planned_runs() if (p[0], p[1]) not in done]

    def execute_runs(
        self,
        experiment_id: UUID | str,
        plan: list[tuple[str, int, int]] | None = None,
        *,
        control: RunControl | None = None,
        checkpoint_every: int | None = 50,
        on_event: Callable[[dict[str, Any]], None] | None = None,
        reuse: bool = True,
    ) -> list[RunOutcome]:
        """Execute runs sequentially with progress events, checkpoints and resumption.

        ``plan`` defaults to :meth:`missing_runs`. A run with an existing checkpoint
        continues from it. Cancelling stops the current run, keeps its checkpoint and
        records nothing for it, so a later call resumes where it stopped.
        """
        definition = self.load_experiment(experiment_id)
        model = self.load_model(definition.model_id, definition.model_version)
        plan = self.missing_runs(experiment_id) if plan is None else plan
        emit = on_event or (lambda _e: None)
        config_hash = definition.config_hash()
        stored: list[RunOutcome] = []
        for i, (condition, replicate, seed) in enumerate(plan):
            if control is not None and control.cancelled:
                break
            if reuse:
                found = self.find_reusable(definition, model, condition, replicate, seed)
                if found is not None:
                    stored.append(self.record_outcome(definition, found))
                    emit(
                        {
                            "kind": "run_finished",
                            "run_id": str(found.record.id),
                            "status": found.record.status,
                            "condition": condition,
                            "replicate": replicate,
                            "reused_from": str(found.record.reused_from),
                        }
                    )
                    continue
            ckpt_path = self.checkpoint_path(definition.id, condition, replicate)
            resume = None
            if ckpt_path.exists():
                candidate = Checkpoint.load(ckpt_path)
                if (
                    candidate.context.get("config_hash") == config_hash
                    and candidate.context.get("seed") == seed
                ):
                    resume = candidate
                else:
                    ckpt_path.unlink()
            context = {
                "config_hash": config_hash,
                "condition": condition,
                "replicate": replicate,
                "seed": seed,
            }
            emit(
                {
                    "kind": "run_started",
                    "index": i,
                    "total": len(plan),
                    "condition": condition,
                    "replicate": replicate,
                    "resumed_from_s": None if resume is None else resume.state.simulation_time,
                }
            )

            def save_checkpoint(
                ck: Checkpoint, path: Path = ckpt_path, ctx: dict[str, Any] = context
            ) -> None:
                ck.context = ctx
                ck.save(path)
                emit({"kind": "checkpoint", "time_s": ck.state.simulation_time, "path": str(path)})

            def report_progress(fraction: float, i: int = i) -> None:
                emit(
                    {
                        "kind": "progress",
                        "run_fraction": fraction,
                        "overall": (i + fraction) / len(plan),
                    }
                )

            outcome = execute_run(
                definition,
                model,
                self.registry,
                condition,
                replicate,
                seed,
                control=control,
                progress=report_progress,
                checkpoint_every=checkpoint_every,
                on_checkpoint=save_checkpoint,
                resume=resume,
            )
            if outcome.record.status == "cancelled":
                emit({"kind": "run_cancelled", "condition": condition, "replicate": replicate})
                break
            stored.append(self.record_outcome(definition, outcome))
            ckpt_path.unlink(missing_ok=True)
            emit(
                {
                    "kind": "run_finished",
                    "run_id": str(outcome.record.id),
                    "status": outcome.record.status,
                    "condition": condition,
                    "replicate": replicate,
                }
            )
        return stored

    # -- model versions ------------------------------------------------------------------
    def list_model_versions(self, model_id: UUID | str) -> list[int]:
        rows = self.db.query(
            "SELECT version FROM models WHERE id=? ORDER BY version", (str(model_id),)
        )
        return [int(r["version"]) for r in rows]

    def diff_model_versions(self, model_id: UUID | str, old: int, new: int) -> ModelDiff:
        return diff_models(self.load_model(model_id, old), self.load_model(model_id, new))

    # -- runs ------------------------------------------------------------------------------
    def list_runs(self, experiment_id: UUID | str | None = None) -> list[RunRecord]:
        sql = "SELECT record_json FROM runs"
        params: tuple[object, ...] = ()
        if experiment_id is not None:
            sql, params = sql + " WHERE experiment_id=?", (str(experiment_id),)
        rows = self.db.query(sql + " ORDER BY started_at, condition, replicate", params)
        return [RunRecord.model_validate_json(r["record_json"]) for r in rows]

    def get_run(self, run_id: UUID | str) -> RunRecord:
        rows = self.db.query("SELECT record_json FROM runs WHERE id LIKE ?", (f"{run_id}%",))
        if len(rows) != 1:
            raise ProjectError(f"no unique run matches '{run_id}'")
        return RunRecord.model_validate_json(rows[0]["record_json"])

    def load_result(self, run_id: UUID | str) -> SimulationResult:
        record = self.get_run(run_id)
        if record.result_path is None:
            raise ProjectError(f"run {run_id} has no stored result")
        result = read_result(self.root / record.result_path)
        if result.data_hash() != record.result_hash:
            raise ProjectError(f"stored result for run {run_id} does not match its run record")
        return result

    def reproduce(self, run_id: UUID | str) -> ReproductionReport:
        record = self.get_run(run_id)
        definition = self.load_experiment(record.experiment_id)
        model = self.load_model(record.model_id, record.model_version)
        report = reproduce_run(
            record, definition, model, self.registry, original=self.load_result(record.id)
        )
        with self.db.transaction() as conn:
            self.db.audit(conn, "run.reproduced", str(record.id), str(report.reproduced))
        return report
