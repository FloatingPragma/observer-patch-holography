"""Local terms. Only the operator on a single contact uses two counter registers."""

from dataclasses import dataclass
from math import isfinite

import numpy as np
from scipy.sparse import csr_matrix, diags, kron

from ...reciprocal_seam_v5.base.cell import PORTS
from ...reciprocal_seam_v6.geometry import build_wilson_dirac
from ..cell import weights
from ..wilson.source import X, Z

LABELS = tuple(range(-3, 4))


@dataclass(frozen=True)
class Law:
    cost: float = PORTS
    contact: float = 2.
    exchange: float = 1.

    def __post_init__(self):
        if not all(isfinite(x) and x >= 0 for x in (self.cost, self.contact, self.exchange)):
            raise ValueError("Nonnegative finite coefficients required")

    def blocks(self):
        # The third entry of weights counts both spins. D already acts on spin.
        return {name: (strength * self.exchange, modes // 2)
                for name, (strength, _, modes) in weights().items()}

    def bond(self):
        """Ordered labels. Sum the positive term once per undirected contact."""
        diff = np.subtract.outer(LABELS, LABELS).ravel()
        return self.contact * (np.diag(diff**2) + np.outer(diff, diff) / diff.size)

    def matter(self, transport, block, profile):
        """Diagonal block in the counter basis, including spin and parity."""
        q = np.asarray(profile)
        if q.shape != (transport.shape[0] // 2,) or not np.isin(q, LABELS).all():
            raise ValueError("Need one counter reading per home")
        strength, _ = self.blocks()[block]
        return (kron(Z, transport) + kron(X, diags(strength * q.repeat(2)))).tocsr()

    def filled_energy(self, transport, profile):
        """Dense independent comparison on small panels, before adding bond mixing."""
        total = self.cost * float(np.sum(np.square(profile, dtype=float)))
        for name, (_, copies) in self.blocks().items():
            energies = np.linalg.eigvalsh(self.matter(transport, name, profile).toarray())
            total += copies * float(np.minimum(energies, 0).sum())
        return total


def hopping(g, phases=None):
    """Use one mean arc as the unit of the *generator* on each deposited sphere."""
    return csr_matrix(np.mean(g["arc"]) * build_wilson_dirac(g, u1_phases=phases))
