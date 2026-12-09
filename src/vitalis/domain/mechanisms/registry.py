"""Mechanism registry with immutable versions.

A (key, version) pair can be registered exactly once. Re-registering it with a
different contract is refused: publish a new version instead. Experiments pin the
contract hash, and reproduction verifies it.
"""

from __future__ import annotations

from vitalis.domain.mechanisms.base import Mechanism
from vitalis.domain.mechanisms.contract import MechanismContract


class MechanismRegistryError(KeyError):
    pass


def _version_tuple(version: str) -> tuple[int, ...]:
    return tuple(int(p) for p in version.split("."))


class MechanismRegistry:
    def __init__(self) -> None:
        self._entries: dict[tuple[str, str], type[Mechanism]] = {}

    def register(self, mechanism_cls: type[Mechanism]) -> MechanismContract:
        contract = mechanism_cls.contract
        key = (contract.key, contract.version)
        existing = self._entries.get(key)
        if existing is not None:
            if existing.contract.content_hash != contract.content_hash:
                raise MechanismRegistryError(
                    f"{contract.key}@{contract.version} is already registered with a different "
                    "contract; mechanism versions are immutable - publish a new version"
                )
            return contract
        self._entries[key] = mechanism_cls
        return contract

    def get(self, key: str, version: str) -> type[Mechanism]:
        try:
            return self._entries[(key, version)]
        except KeyError:
            raise MechanismRegistryError(f"mechanism {key}@{version} is not registered") from None

    def has(self, key: str, version: str) -> bool:
        return (key, version) in self._entries

    def versions(self, key: str) -> list[str]:
        return sorted((v for k, v in self._entries if k == key), key=_version_tuple)

    def latest(self, key: str) -> type[Mechanism]:
        versions = self.versions(key)
        if not versions:
            raise MechanismRegistryError(f"mechanism {key} is not registered")
        return self._entries[(key, versions[-1])]

    def contracts(self) -> list[MechanismContract]:
        return [cls.contract for cls in self._entries.values()]


def default_registry() -> MechanismRegistry:
    from vitalis.domain.mechanisms.library import BUILTIN_MECHANISMS

    registry = MechanismRegistry()
    for cls in BUILTIN_MECHANISMS:
        registry.register(cls)
    return registry
