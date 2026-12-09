"""Vectorized evaluation of reaction fluxes and propensities.

Introduced after the Sprint 2 performance baseline showed per-mechanism Python calls
dominating run time (about 4 us per mechanism per evaluation). Mass-action mechanisms are
evaluated together with NumPy; other mechanisms keep their own ``flux``/``propensity``.

The kernel multiplies factors in exactly the same order as
:class:`MassActionReaction`, so it gives **bitwise identical** results to per-mechanism
evaluation (verified by tests). That keeps reproduction exact across this optimization.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import cast

import numpy as np
from scipy import sparse

from vitalis.domain.mechanisms.base import Mechanism
from vitalis.domain.mechanisms.library.mass_action import MassActionReaction

#: Above this many mechanisms the stoichiometry product uses a sparse matrix.
SPARSE_THRESHOLD = 200


class FluxKernel:
    def __init__(self, mechanisms: Sequence[Mechanism], stoichiometry: np.ndarray) -> None:
        self.n = len(mechanisms)
        self.mechanisms = list(mechanisms)
        ma = [i for i, m in enumerate(mechanisms) if type(m) is MassActionReaction]
        mass_action = {i: cast(MassActionReaction, mechanisms[i]) for i in ma}
        self.ma_rows = np.array(ma, dtype=int)
        self.other_rows = [
            i for i in range(self.n) if type(mechanisms[i]) is not MassActionReaction
        ]
        width = max((len(m._idx) for m in mass_action.values()), default=0)
        n_vars = stoichiometry.shape[0]
        # Padded index matrix; padding points to an appended constant slot.
        self.pad = n_vars
        self.idx = np.full((len(ma), width), self.pad, dtype=int)
        self.stoich = np.zeros((len(ma), width), dtype=float)
        self.k = np.zeros(len(ma), dtype=float)
        for row, i in enumerate(ma):
            m = mass_action[i]
            r = len(m._idx)
            self.idx[row, :r] = m._idx
            self.stoich[row, :r] = m._stoich
            self.k[row] = m._k
        self.istoich = self.stoich.astype(int)
        self.width = width
        self.matrix: np.ndarray | sparse.csr_matrix = (
            sparse.csr_matrix(stoichiometry) if self.n >= SPARSE_THRESHOLD else stoichiometry
        )

    def _extended(self, y: np.ndarray, fill: float) -> np.ndarray:
        ext = np.empty(len(y) + 1)
        ext[:-1] = y
        ext[-1] = fill
        return ext

    def fluxes(self, y: np.ndarray) -> np.ndarray:
        out = np.empty(self.n)
        if len(self.ma_rows):
            conc = np.maximum(self._extended(y, 1.0)[self.idx], 0.0)
            prod = np.ones(len(self.ma_rows))
            for col in range(self.width):
                # Padded slots: 1.0 ** 0.0 == 1.0 exactly, so padding never changes values.
                prod *= conc[:, col] ** self.stoich[:, col]
            out[self.ma_rows] = self.k * prod
        for i in self.other_rows:
            out[i] = self.mechanisms[i].flux(y)
        return out

    def rhs(self, y: np.ndarray) -> np.ndarray:
        return np.asarray(self.matrix @ self.fluxes(y), dtype=float)

    def propensities(self, y: np.ndarray) -> np.ndarray:
        out = np.empty(self.n)
        if len(self.ma_rows):
            n = np.rint(self._extended(y, 0.0)[self.idx])
            a = self.k.copy()
            for col in range(self.width):
                s = self.istoich[:, col]
                comb = np.ones(len(a))
                active = s > 0
                if active.any():
                    nn, ss = n[active, col], s[active]
                    # C(n, s) by the falling factorial (exact for counts < 2**53).
                    c = np.ones(len(nn))
                    for j in range(int(ss.max())):
                        c = np.where(j < ss, c * (nn - j) / (j + 1), c)
                    comb[active] = np.where(nn < ss, 0.0, c)
                a *= comb
            out[self.ma_rows] = a
        for i in self.other_rows:
            out[i] = self.mechanisms[i].propensity(y)
        return out
