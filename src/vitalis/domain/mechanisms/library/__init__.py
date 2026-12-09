"""Built-in, benchmark-tested mechanism implementations."""

from vitalis.domain.mechanisms.library.mass_action import MassActionReaction
from vitalis.domain.mechanisms.library.michaelis_menten import MichaelisMentenReaction

BUILTIN_MECHANISMS = (MassActionReaction, MichaelisMentenReaction)

__all__ = ["BUILTIN_MECHANISMS", "MassActionReaction", "MichaelisMentenReaction"]
