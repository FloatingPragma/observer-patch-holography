"""A charged load reads a lifted gateway circuit against a stationary bypass on its own cell."""
from functools import lru_cache

import numpy as np
from scipy.linalg import expm

from . import law
from .gateway_flux import apparatus


TRIALS = 8192


def check(actual, expected, message):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10, equal_nan=False, err_msg=message)


@lru_cache(maxsize=None)
def _pulse(species, units, quarters):
    seam = law.seam_at(units, species.rule, species.kappa)
    outgoing = expm((-0.5j * np.pi * quarters) * seam.h) @ seam.J
    reduced = seam.J.conj().T @ outgoing
    check(outgoing, seam.J @ reduced, 'the pulse wrote to a collar')
    vacuum = seam.loads.index((0, 0))
    check(reduced[:, vacuum], np.eye(len(reduced))[:, vacuum], 'idle bypass acquired an amplitude or phase')
    pair = [seam.loads.index(p) for p in ((1, 0), (0, 1))]
    block = reduced[np.ix_(pair, pair)]
    check(block.conj().T @ block, np.eye(2), 'a charged load left the one-load sector')
    return block


class Meter:
    def __init__(self, loops):
        self.size = loops.car.n
        self.links = {}
        for a, b in loops.car.seams:
            for u, v, sign in ((a, b, 1), (b, a, -1)):
                self.links[u, v] = (law.link_units(u, v), (a, b), sign)

    def ports(self, species, walk, bypass, added):
        """Return the two labelled probabilities, checking every other output on the entire carrier."""
        walk = tuple(walk)
        if (not isinstance(bypass, (int, np.integer)) or isinstance(bypass, bool)
                or not 0 <= bypass < self.size
                or any(not isinstance(p, (int, np.integer)) or isinstance(p, bool) for p in walk)):
            raise ValueError('expected integer detector port IDs')
        walk = tuple(map(int, walk))
        bypass = int(bypass)
        if not walk or walk[-1] != walk[0] or bypass in walk or species not in law.FRAMED:
            raise ValueError('expected a closed charged walk with an unused bypass')
        active = walk[0]
        for edge, shift in added.items():
            if (edge not in self.links or edge[0] >= edge[1]
                    or any(not isinstance(p, (int, np.integer)) or isinstance(p, bool) for p in edge)
                    or isinstance(shift, bool)
                    or not isinstance(shift, (int, np.integer))):
                raise ValueError('expected integer shifts on increasing native seam pairs')
        state = np.zeros(self.size, dtype=complex)
        state[bypass] = 1

        def apply(u, v, quarters):
            if (u, v) not in self.links:
                raise ValueError('pulse addresses a nonseam')
            base, edge, sign = self.links[u, v]
            units = species.load * (base + sign * int(added.get(edge, 0))) % law.MOD
            block = _pulse(species, units, quarters)
            x, y = state[u], state[v]
            state[u] = block[0, 0]*x + block[0, 1]*y
            state[v] = block[1, 0]*x + block[1, 1]*y

        apply(active, bypass, 1)
        for u, v in zip(walk, walk[1:]):
            apply(u, v, 2)
        apply(active, bypass, 3)
        p = abs(state[[active, bypass]])**2
        state[[active, bypass]] = 0
        if not (abs(p.sum() - 1) < 1e-10 and np.linalg.norm(state) < 1e-10):
            raise ArithmeticError('port probabilities lost a branch of the experiment')
        # Roundoff can put a deterministic probability just above one.
        return p.clip(0, 1)

    def settings(self, species, walk, added):
        bypass, triangle = apparatus(walk)
        return np.array([self.ports(species, path, bypass, added)
                         for path in (walk, triangle[:-1] + walk)])


@lru_cache(maxsize=None)
def templates(species):
    if species not in law.FRAMED:
        raise ValueError('the reader needs a framed load')
    period = law.MOD // int(np.gcd(law.MOD, abs(species.load)))
    flux = np.arange(period)[:, None] + np.array([0, law.LINK_FLUX])
    return np.sin(np.pi * species.load * flux / law.MOD)**2


def decode(species, active):
    """Nearest two-setting signature in maximum norm. Ties take the least residue."""
    data = np.asarray(active)
    if (data.ndim != 2 or data.shape[1] != 2 or data.dtype.kind not in 'fiu' or not np.isfinite(data).all()
            or (data < 0).any() or (data > 1).any()):
        raise ValueError('expected two active-port probabilities per loop')
    distance = abs(data[:, None, :] - templates(species)).max(axis=2)
    return distance.argmin(axis=1)


def decode_counts(loops, counts):
    """Recover a representative of the external field from two active counts per face at charge −3."""
    data = np.asarray(counts, dtype=object)
    if (data.shape != (len(loops.faces), 2)
            or any(isinstance(v, bool) or not isinstance(v, (int, np.integer))
                   or not 0 <= v <= TRIALS for v in data.flat)):
        raise ValueError('expected two bounded integer counts per face')
    return loops.solve(decode(law.B, data.astype(int) / TRIALS))
