"""Background experiment execution in an isolated worker process.

The UI (or any caller) never runs simulations on its own thread. An
:class:`ExperimentWorker` starts a *spawned* child process that opens the project,
executes the experiment's missing runs with checkpoints, and records each completed
run itself. The parent communicates only through two queues:

* commands (parent -> child): ``pause``, ``resume``, ``cancel``;
* events (child -> parent): ``started``, ``run_started``, ``progress``, ``checkpoint``,
  ``run_finished``, ``run_cancelled``, ``paused``, ``resumed``, ``finished``, ``error``.

Because the child writes to the project database itself, a crash of the UI does not lose
finished runs, and a crash of the worker loses at most the work since the last
checkpoint, which the next execution resumes automatically.
"""

from __future__ import annotations

import multiprocessing
import queue as queue_module
import threading
import traceback
from dataclasses import dataclass, field
from multiprocessing.context import SpawnProcess
from pathlib import Path
from typing import Any

from vitalis.simulation.engine import RunControl

_STOP = "__stop__"


@dataclass
class WorkerEvent:
    kind: str
    data: dict[str, Any] = field(default_factory=dict)


def _listen(commands: Any, control: RunControl, events: Any) -> None:
    while True:
        cmd = commands.get()
        if cmd == _STOP:
            return
        if cmd == "pause":
            control.pause()
            events.put({"kind": "paused"})
        elif cmd == "resume":
            control.resume()
            events.put({"kind": "resumed"})
        elif cmd == "cancel":
            control.cancel()


def _worker_main(
    project_root: str,
    experiment_id: str,
    commands: Any,
    events: Any,
    checkpoint_every: int | None,
) -> None:
    from vitalis.application.projects import Project

    control = RunControl()
    listener = threading.Thread(target=_listen, args=(commands, control, events), daemon=True)
    listener.start()
    try:
        with Project.open(project_root) as project:
            plan = project.missing_runs(experiment_id)
            events.put({"kind": "started", "planned_runs": len(plan)})
            stored = project.execute_runs(
                experiment_id,
                plan,
                control=control,
                checkpoint_every=checkpoint_every,
                on_event=events.put,
            )
            status = "cancelled" if control.cancelled else "completed"
            events.put(
                {
                    "kind": "finished",
                    "status": status,
                    "recorded_runs": len(stored),
                    "run_ids": [str(o.record.id) for o in stored],
                }
            )
    except Exception as exc:  # reported to the parent, never swallowed
        events.put({"kind": "error", "message": str(exc), "traceback": traceback.format_exc()})
        events.put({"kind": "finished", "status": "failed", "recorded_runs": 0, "run_ids": []})


class ExperimentWorker:
    def __init__(
        self, project_root: Path | str, experiment_id: str, *, checkpoint_every: int | None = 50
    ) -> None:
        self._ctx = multiprocessing.get_context("spawn")
        self._commands = self._ctx.Queue()
        self._events = self._ctx.Queue()
        self.project_root = str(project_root)
        self.experiment_id = str(experiment_id)
        self.checkpoint_every = checkpoint_every
        self._process: SpawnProcess | None = None
        self.finished: WorkerEvent | None = None

    def start(self) -> None:
        if self._process is not None:
            raise RuntimeError("worker already started")
        self._process = self._ctx.Process(
            target=_worker_main,
            args=(
                self.project_root,
                self.experiment_id,
                self._commands,
                self._events,
                self.checkpoint_every,
            ),
            daemon=True,
            name=f"vitalis-experiment-{self.experiment_id[:8]}",
        )
        self._process.start()

    def pause(self) -> None:
        self._commands.put("pause")

    def resume(self) -> None:
        self._commands.put("resume")

    def cancel(self) -> None:
        self._commands.put("cancel")

    def poll(self, timeout: float = 0.0) -> list[WorkerEvent]:
        """Drain pending events without blocking longer than ``timeout`` for the first."""
        out: list[WorkerEvent] = []
        block = timeout > 0
        while True:
            try:
                raw = self._events.get(block=block, timeout=timeout if block else None)
            except queue_module.Empty:
                break
            block = False
            event = WorkerEvent(kind=raw.pop("kind"), data=raw)
            if event.kind == "finished":
                self.finished = event
                self._commands.put(_STOP)
            out.append(event)
        return out

    @property
    def is_running(self) -> bool:
        return self._process is not None and self._process.is_alive() and self.finished is None

    def wait(self, timeout: float = 120.0) -> list[WorkerEvent]:
        """Block until the worker finishes (for scripts and tests); returns all events."""
        events: list[WorkerEvent] = []
        import time

        deadline = time.monotonic() + timeout
        while self.finished is None and time.monotonic() < deadline:
            events.extend(self.poll(timeout=0.2))
        if self._process is not None:
            self._process.join(timeout=10)
        if self.finished is None:
            raise TimeoutError("experiment worker did not finish in time")
        return events

    def terminate(self) -> None:
        if self._process is not None and self._process.is_alive():
            self._process.terminate()
            self._process.join(timeout=5)
