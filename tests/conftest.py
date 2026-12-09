from __future__ import annotations

from collections.abc import Callable

import pytest

from vitalis.biology.molecular.examples import build_enzyme_kinetics_model
from vitalis.domain.entities import BiologicalEntity, EntityType
from vitalis.domain.mechanisms import MechanismRegistry, default_registry
from vitalis.domain.model import MechanismBinding, ModelDefinition, PortBinding
from vitalis.domain.units import Q, Quantity

MA = ("vitalis.kinetics.mass_action", "1.0.0")


@pytest.fixture
def registry() -> MechanismRegistry:
    return default_registry()


@pytest.fixture
def enzyme_model() -> ModelDefinition:
    return build_enzyme_kinetics_model()


def mass_action(
    label: str,
    reactants: list[tuple[BiologicalEntity, int]],
    products: list[tuple[BiologicalEntity, int]],
    k: Quantity,
) -> MechanismBinding:
    return MechanismBinding(
        label=label,
        mechanism_key=MA[0],
        mechanism_version=MA[1],
        ports={
            "reactants": [PortBinding(entity_id=e.id, stoichiometry=s) for e, s in reactants],
            "products": [PortBinding(entity_id=e.id, stoichiometry=s) for e, s in products],
        },
        parameters={"k": k},
    )


ReactionBuilder = Callable[..., ModelDefinition]


@pytest.fixture
def reaction_model() -> ReactionBuilder:
    """Build a model from species initial values and (label, reactants, products, k) tuples."""

    def build(species: dict[str, Quantity], reactions: list[tuple]) -> ModelDefinition:  # type: ignore[type-arg]
        model = ModelDefinition("test model")
        ents = {
            name: model.graph.add_entity(
                BiologicalEntity(entity_type=EntityType.MOLECULE, name=name)
            )
            for name in species
        }
        for name, q in species.items():
            model.set_initial(ents[name].id, q)
        for label, reactants, products, k in reactions:
            model.add_binding(
                mass_action(
                    label,
                    [(ents[n], s) for n, s in reactants],
                    [(ents[n], s) for n, s in products],
                    k,
                )
            )
        return model

    return build


__all__ = ["MA", "Q", "mass_action"]
