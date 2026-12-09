"""Experiments: immutable definitions, executed runs and reproduction.

An experiment pins an exact model version (by content hash), a solver configuration,
a set of conditions (control + treatments) and a base seed. Replicate seeds are
derived deterministically and shared across conditions (common random numbers), so
condition differences are not confounded by sampling noise.
"""

from __future__ import annotations

import multiprocessing
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from typing import Any
from uuid import UUID

import numpy as np
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    SerializerFunctionWrapHandler,
    model_serializer,
    model_validator,
)

from vitalis.domain.identifiers import new_id, utc_now
from vitalis.domain.mechanisms.registry import MechanismRegistry, MechanismRegistryError
from vitalis.domain.model import ModelDefinition
from vitalis.domain.provenance import SoftwareEnvironment
from vitalis.domain.representation import Representation
from vitalis.domain.review import RunReview
from vitalis.domain.units import Quantity
from vitalis.graph.serialization import content_hash
from vitalis.simulation.checkpoints import Checkpoint
from vitalis.simulation.engine import CheckpointCallback, ProgressCallback, RunControl
from vitalis.simulation.events import Intervention
from vitalis.simulation.factory import COMPATIBLE_SOLVERS, compile_for, create_simulation
from vitalis.simulation.results import SimulationResult
from vitalis.simulation.solvers.base import SolverConfiguration

#: Version of the run-key recipe (:meth:`ExperimentDefinition.run_key`). Keys of another
#: format never match, so changing the recipe can only prevent reuse, never cause it.
RUN_KEY_FORMAT = 2


class ExperimentCondition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str = Field(min_length=1)
    description: str | None = None
    parameter_overrides: dict[str, Quantity] = Field(default_factory=dict)
    initial_overrides: dict[str, Quantity] = Field(default_factory=dict)
    #: Timed experimenter actions (boluses, wash-outs, knock-downs).
    interventions: tuple[Intervention, ...] = ()

    @model_serializer(mode="wrap")
    def _omit_empty_interventions(self, handler: SerializerFunctionWrapHandler) -> Any:
        # Omitted when empty so that definitions saved before interventions existed
        # keep exactly the same content hash.
        data = handler(self)
        if not self.interventions:
            data.pop("interventions", None)
        return data


class SweepAxis(BaseModel):
    """One axis of a parameter sweep: a parameter (``binding.parameter``) or an initial
    condition (``entity`` / ``entity:variable``) and the values it takes."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    reference: str = Field(min_length=1)
    values: tuple[Quantity, ...] = Field(min_length=1)
    log: bool = False


class ExperimentDefinition(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    id: UUID = Field(default_factory=new_id)
    name: str
    hypothesis: str | None = None
    model_id: UUID
    model_version: int
    model_hash: str
    representation: Representation
    solver: SolverConfiguration
    control: ExperimentCondition = ExperimentCondition(name="control")
    treatments: tuple[ExperimentCondition, ...] = ()
    replicates: int = Field(default=1, ge=1, le=10_000)
    base_seed: int = Field(ge=0)
    parent_experiment_id: UUID | None = None
    changes_from_parent: tuple[str, ...] = ()
    created_at: datetime = Field(default_factory=utc_now)
    #: Set for parameter sweeps: the axes, in order. Treatments are the grid points in
    #: row-major order (the last axis varies fastest). Omitted when unset, so other
    #: experiments keep their content hash.
    sweep: tuple[SweepAxis, ...] | None = None

    @model_serializer(mode="wrap")
    def _omit_unset_sweep(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if self.sweep is None:
            data.pop("sweep", None)
        return data

    @model_validator(mode="after")
    def _unique_conditions(self) -> ExperimentDefinition:
        names = [c.name for c in self.conditions]
        if len(names) != len(set(names)):
            raise ValueError("condition names must be unique")
        if self.solver.kind not in COMPATIBLE_SOLVERS[self.representation]:
            raise ValueError(
                f"solver '{self.solver.kind.value}' cannot run the "
                f"'{self.representation.value}' representation"
            )
        return self

    @classmethod
    def for_model(cls, model: ModelDefinition, **fields: Any) -> ExperimentDefinition:
        return cls(
            model_id=model.id,
            model_version=model.version,
            model_hash=model.content_hash(),
            **fields,
        )

    @property
    def conditions(self) -> tuple[ExperimentCondition, ...]:
        return (self.control, *self.treatments)

    def condition(self, name: str) -> ExperimentCondition:
        for c in self.conditions:
            if c.name == name:
                return c
        raise KeyError(f"experiment has no condition '{name}'")

    def replicate_seeds(self) -> list[int]:
        children = np.random.SeedSequence(self.base_seed).spawn(self.replicates)
        return [int(c.generate_state(1, dtype=np.uint64)[0] >> np.uint64(1)) for c in children]

    def planned_runs(self) -> list[tuple[str, int, int]]:
        """Every (condition, replicate, seed) this experiment executes, in order."""
        seeds = self.replicate_seeds()
        return [(c.name, r, seed) for c in self.conditions for r, seed in enumerate(seeds)]

    def config_hash(self) -> str:
        return content_hash(self.model_dump(mode="json"))

    def run_key(
        self,
        condition: str,
        seed: int,
        mechanisms: Any,
        environment: SoftwareEnvironment,
        code_fingerprint: str,
    ) -> str:
        """Identity of a simulation: everything that determines its result, and nothing
        else (no names, ids or dates). Two runs with the same key compute the same thing,
        so a completed one can be reused instead of being executed again.

        ``mechanisms`` are the run's mechanism version records (key, version, contract
        hash). ``environment`` (VITALIS, Python, NumPy and SciPy versions, platform) and
        ``code_fingerprint`` (:func:`~vitalis.domain.provenance.simulation_code_fingerprint`)
        tie the key to the software that computes the result, so changed code, even
        without a version bump, never reuses results computed by other code.
        """
        c = self.condition(condition).model_dump(mode="json")
        return content_hash(
            {
                "key_format": RUN_KEY_FORMAT,
                "model_hash": self.model_hash,
                "representation": self.representation.value,
                "solver": self.solver.model_dump(mode="json"),
                "parameter_overrides": c["parameter_overrides"],
                "initial_overrides": c["initial_overrides"],
                "interventions": c.get("interventions", []),
                "seed": int(seed),
                "mechanisms": sorted(
                    (str(m.binding_id), m.key, m.version, m.contract_hash) for m in mechanisms
                ),
                "environment": environment.model_dump(mode="json"),
                "code": code_fingerprint,
            }
        )

    def branch(self, name: str, **changes: Any) -> ExperimentDefinition:
        """Create a child experiment; every changed field is recorded."""
        forbidden = {"id", "parent_experiment_id", "changes_from_parent", "created_at"}
        if forbidden & changes.keys():
            raise ValueError(f"cannot set {forbidden & changes.keys()} when branching")
        before = self.model_dump(mode="json")
        child = self.model_copy(
            update={
                "id": new_id(),
                "name": name,
                "parent_experiment_id": self.id,
                "created_at": utc_now(),
                **changes,
            }
        )
        child = ExperimentDefinition.model_validate(child.model_dump())  # re-validate
        after = child.model_dump(mode="json")
        diff = tuple(
            f"{k}: {before.get(k)!r} -> {after.get(k)!r}"
            for k in sorted(changes)
            if before.get(k) != after.get(k)
        )
        return child.model_copy(update={"changes_from_parent": diff})


class MechanismVersionRecord(BaseModel):
    model_config = ConfigDict(frozen=True)

    binding_id: str
    binding_ref: str
    key: str
    version: str
    contract_hash: str


class RunRecord(BaseModel):
    """Immutable record of one executed simulation."""

    model_config = ConfigDict(frozen=True)

    id: UUID = Field(default_factory=new_id)
    experiment_id: UUID
    experiment_config_hash: str
    condition: str
    replicate: int
    seed: int
    status: str
    model_id: UUID
    model_version: int
    model_hash: str
    representation: str
    mechanism_versions: tuple[MechanismVersionRecord, ...]
    solver: dict[str, Any]
    overrides: dict[str, Any]
    environment: SoftwareEnvironment
    result_hash: str
    validation_issues: tuple[str, ...] = ()
    solver_statistics: dict[str, Any] = Field(default_factory=dict)
    started_at: datetime
    finished_at: datetime
    wall_time_s: float
    result_path: str | None = None
    events: tuple[str, ...] = ()  # applied interventions / discrete events
    resumed_from_s: float | None = None  # set when completed from a checkpoint
    #: Set when this run was not executed but reused: an earlier completed run with the
    #: same run key (same model, configuration, overrides and seed) computed it.
    reused_from: UUID | None = None
    #: Review state of the model's components when the run was recorded (spec: alopecia
    #: extension v1.1, §3.3). Omitted when unset (records made before reviews existed).
    review: RunReview | None = None

    @model_serializer(mode="wrap")
    def _omit_unset_review(self, handler: SerializerFunctionWrapHandler) -> Any:
        data = handler(self)
        if self.review is None:
            data.pop("review", None)
        return data


def mechanism_records(
    model: ModelDefinition, registry: MechanismRegistry
) -> tuple[MechanismVersionRecord, ...] | None:
    """The mechanism version records a run of ``model`` will carry, without compiling it
    (None if a mechanism is not registered: such a run cannot be reused)."""
    out = []
    for b in model.bindings.values():
        try:
            contract = registry.get(b.mechanism_key, b.mechanism_version).contract
        except MechanismRegistryError:
            return None
        out.append(
            MechanismVersionRecord(
                binding_id=str(b.id),
                binding_ref=b.ref,
                key=contract.key,
                version=contract.version,
                contract_hash=contract.content_hash,
            )
        )
    return tuple(out)


@dataclass(frozen=True)
class RunOutcome:
    record: RunRecord
    result: SimulationResult


class ExperimentError(RuntimeError):
    pass


def _check_model(definition: ExperimentDefinition, model: ModelDefinition) -> None:
    if (model.id, model.version) != (definition.model_id, definition.model_version):
        raise ExperimentError(
            f"experiment targets model {definition.model_id} v{definition.model_version}, "
            f"got {model.id} v{model.version}"
        )
    actual = model.content_hash()
    if actual != definition.model_hash:
        raise ExperimentError(
            f"model content hash {actual[:12]} does not match the experiment's pinned hash "
            f"{definition.model_hash[:12]}; the model changed without a version bump"
        )


def execute_run(
    definition: ExperimentDefinition,
    model: ModelDefinition,
    registry: MechanismRegistry,
    condition_name: str,
    replicate: int,
    seed: int,
    *,
    control: RunControl | None = None,
    progress: ProgressCallback | None = None,
    checkpoint_every: int | None = None,
    on_checkpoint: CheckpointCallback | None = None,
    resume: Checkpoint | None = None,
) -> RunOutcome:
    condition = definition.condition(condition_name)
    compiled = compile_for(
        model,
        registry,
        definition.representation,
        parameter_overrides=condition.parameter_overrides,
        initial_overrides=condition.initial_overrides,
    )
    started = utc_now()
    simulation = create_simulation(
        compiled, definition.solver, seed=seed, interventions=condition.interventions
    )
    result = simulation.run(
        control=control,
        progress=progress,
        checkpoint_every=checkpoint_every,
        on_checkpoint=on_checkpoint,
        resume=resume,
    )
    finished = utc_now()
    record = RunRecord(
        experiment_id=definition.id,
        experiment_config_hash=definition.config_hash(),
        condition=condition.name,
        replicate=replicate,
        seed=seed,
        status=result.status.value,
        model_id=model.id,
        model_version=model.version,
        model_hash=compiled.model_hash,
        representation=compiled.representation.value,
        mechanism_versions=tuple(
            MechanismVersionRecord(**vars(mv)) for mv in compiled.mechanism_versions
        ),
        solver=definition.solver.model_dump(mode="json"),
        overrides=compiled.overrides,
        environment=SoftwareEnvironment.capture(),
        result_hash=result.data_hash(),
        validation_issues=tuple(str(i) for i in result.validation.issues),
        solver_statistics=result.metadata.get("solver_statistics", {}),
        started_at=started,
        finished_at=finished,
        wall_time_s=float(result.metadata.get("wall_time_s", 0.0)),
        events=tuple(
            f"t={e['time_s']:g}s {e['description']}"
            + (" (clipped to zero)" if e["clipped_to_zero"] else "")
            for e in result.metadata.get("events", [])
        ),
        resumed_from_s=result.metadata.get("resumed_from_s"),
    )
    return RunOutcome(record=record, result=result)


def _execute_job(
    args: tuple[str, dict[str, Any], MechanismRegistry, str, int, int],
) -> RunOutcome:
    """Worker-process entry point (top level so it can be pickled)."""
    definition_json, model_doc, registry, condition, replicate, seed = args
    definition = ExperimentDefinition.model_validate_json(definition_json)
    model = ModelDefinition.from_document(model_doc)
    return execute_run(definition, model, registry, condition, replicate, seed)


def run_experiment(
    definition: ExperimentDefinition,
    model: ModelDefinition,
    registry: MechanismRegistry,
    *,
    workers: int = 1,
    on_outcome: Callable[[RunOutcome], None] | None = None,
    plan: list[tuple[str, int, int]] | None = None,
) -> list[RunOutcome]:
    """Execute every planned run (or the given subset ``plan``).

    With ``workers > 1`` runs execute in isolated worker processes. Results are
    identical to sequential execution because every run is fully determined by its
    recorded seed and configuration.
    """
    _check_model(definition, model)
    plan = definition.planned_runs() if plan is None else plan
    outcomes: list[RunOutcome] = []
    if not plan:
        return outcomes
    if workers <= 1 or len(plan) == 1:
        for condition, replicate, seed in plan:
            outcome = execute_run(definition, model, registry, condition, replicate, seed)
            outcomes.append(outcome)
            if on_outcome is not None:
                on_outcome(outcome)
        return outcomes
    jobs = [
        (definition.model_dump_json(), model.to_document(), registry, c, r, s) for c, r, s in plan
    ]
    ctx = multiprocessing.get_context("spawn")  # safe with threads and Qt
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs)), mp_context=ctx) as pool:
        for outcome in pool.map(_execute_job, jobs):
            outcomes.append(outcome)
            if on_outcome is not None:
                on_outcome(outcome)
    return outcomes


class ReproductionReport(BaseModel):
    run_id: UUID
    reproduced: bool
    original_hash: str
    reproduced_hash: str | None = None
    max_abs_difference: float | None = None
    problems: list[str] = Field(default_factory=list)
    environment_differences: list[str] = Field(default_factory=list)


def reproduce_run(
    record: RunRecord,
    definition: ExperimentDefinition,
    model: ModelDefinition,
    registry: MechanismRegistry,
    original: SimulationResult | None = None,
) -> ReproductionReport:
    report = ReproductionReport(
        run_id=record.id,
        reproduced=False,
        original_hash=record.result_hash,
        environment_differences=record.environment.differences(SoftwareEnvironment.capture()),
    )
    if definition.config_hash() != record.experiment_config_hash:
        report.problems.append("experiment definition changed since the run")
    if model.content_hash() != record.model_hash:
        report.problems.append("model content differs from the recorded model hash")
    for mv in record.mechanism_versions:
        try:
            current = registry.get(mv.key, mv.version).contract.content_hash
        except MechanismRegistryError:
            report.problems.append(f"mechanism {mv.key}@{mv.version} is no longer registered")
            continue
        if current != mv.contract_hash:
            report.problems.append(f"mechanism {mv.key}@{mv.version} contract changed")
    if report.problems:
        return report
    outcome = execute_run(
        definition, model, registry, record.condition, record.replicate, record.seed
    )
    report.reproduced_hash = outcome.record.result_hash
    report.reproduced = outcome.record.result_hash == record.result_hash
    if original is not None and original.values.shape == outcome.result.values.shape:
        report.max_abs_difference = float(np.max(np.abs(original.values - outcome.result.values)))
    if original is not None:
        scheme_key = "integration_segment_observations"
        then = original.metadata.get(scheme_key)
        now = outcome.result.metadata.get(scheme_key)
        if then != now:
            was = "restart at every observation" if then is None else f"{then}-observation segments"
            report.environment_differences.append(
                f"engine integration scheme: recorded {was}, current {now}-observation segments"
            )
    if not report.reproduced:
        report.problems.append("re-executed observations differ from the recorded result")
    return report


def summarize(outcomes: list[RunOutcome], variable: str) -> dict[str, dict[str, float]]:
    """Mean / std / n of a variable's final value per condition."""
    by_condition: dict[str, list[float]] = {}
    for o in outcomes:
        by_condition.setdefault(o.record.condition, []).append(o.result.final(variable))
    return {
        c: {
            "mean": float(np.mean(v)),
            "std": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0,
            "n": float(len(v)),
        }
        for c, v in by_condition.items()
    }
