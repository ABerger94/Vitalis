"""Solver adapters behind a common interface."""

from vitalis.simulation.solvers.base import (
    SimulationSolver,
    SolverConfiguration,
    SolverError,
    SolverKind,
    get_solver,
)

__all__ = ["SimulationSolver", "SolverConfiguration", "SolverError", "SolverKind", "get_solver"]
