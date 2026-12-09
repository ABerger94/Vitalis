"""Stable identifiers and timestamps."""

from __future__ import annotations

from datetime import UTC, datetime
from uuid import UUID, uuid4, uuid5

#: Namespace for deterministic identifiers (e.g. mechanism contract ids).
VITALIS_NAMESPACE = UUID("6f1c2a9e-4b7d-5e3a-9c1f-0a2b3c4d5e6f")


def new_id() -> UUID:
    """Return a new random identifier for a user-created object."""
    return uuid4()


def stable_id(name: str) -> UUID:
    """Return a deterministic identifier derived from ``name``."""
    return uuid5(VITALIS_NAMESPACE, name)


def utc_now() -> datetime:
    return datetime.now(UTC)
