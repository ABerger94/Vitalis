import pytest
from pydantic import ValidationError

from vitalis.domain.mechanisms import MechanismRegistry, default_registry
from vitalis.domain.mechanisms.contract import PortRole
from vitalis.domain.mechanisms.library import MassActionReaction
from vitalis.domain.mechanisms.registry import MechanismRegistryError


def test_contract_is_immutable_and_hashed() -> None:
    contract = MassActionReaction.contract
    with pytest.raises(ValidationError):
        contract.version = "9.9.9"  # type: ignore[misc]
    assert len(contract.content_hash) == 64
    assert contract.id == MassActionReaction.contract.id  # deterministic
    assert {p.name for p in contract.input_ports} == {"reactants"}
    assert {p.name for p in contract.output_ports} == {"reactants", "products"}
    assert contract.port("products").role is PortRole.PRODUCED  # type: ignore[union-attr]
    assert contract.assumptions and contract.limitations


def test_registry_refuses_to_mutate_a_published_version() -> None:
    registry = default_registry()
    registry.register(MassActionReaction)  # identical re-registration is idempotent

    class Tampered(MassActionReaction):
        contract = MassActionReaction.contract.model_copy(update={"description": "changed"})

    with pytest.raises(MechanismRegistryError, match="immutable"):
        registry.register(Tampered)

    class NextVersion(MassActionReaction):
        contract = MassActionReaction.contract.model_copy(update={"version": "1.1.0"})

    registry.register(NextVersion)
    assert registry.versions("vitalis.kinetics.mass_action") == ["1.0.0", "1.1.0"]
    assert registry.latest("vitalis.kinetics.mass_action") is NextVersion
    assert registry.get("vitalis.kinetics.mass_action", "1.0.0") is MassActionReaction


def test_unknown_mechanism() -> None:
    with pytest.raises(MechanismRegistryError):
        MechanismRegistry().get("vitalis.kinetics.mass_action", "1.0.0")
    with pytest.raises(MechanismRegistryError):
        MechanismRegistry().latest("nope.nope")


def test_invalid_contract_key_and_version() -> None:
    with pytest.raises(ValidationError):
        MassActionReaction.contract.model_validate(
            {**MassActionReaction.contract.model_dump(), "version": "1.0"}
        )
