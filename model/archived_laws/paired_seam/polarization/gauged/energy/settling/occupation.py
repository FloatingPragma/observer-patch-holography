"""Distinguish addition and removal in an unknown, neutral, zero-flux word."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from .....conversion import times
from .....reader import Band
from .neighbours import product


# Signed changes of the ten slot populations at receiver 0. No charge enters.
CHARGE = np.repeat([-1, -1, -1, 3, 0], 2)
E = np.eye(10, dtype=int)
MOVES = np.array([E[0]-E[j] for j in range(1, 6)] +
                 [E[6]-E[7], E[8]-E[9], E[8]+E[9], E[0]+E[2]+E[4]+E[6]])
POPULATIONS = np.array(np.unravel_index(np.arange(3**10), (3,)*10)).T-1


def norm(matrix):
    return float(np.linalg.norm(matrix, np.inf))


@dataclass(frozen=True)
class Inverse:
    matrix: np.ndarray
    left: np.ndarray
    radius: float

    def solve(self, data, lower, upper):
        centre = data @ self.left.T
        integers = np.rint(centre)
        if (not np.isfinite(centre).all() or self.radius >= .5
                or np.any(abs(integers-centre) > self.radius)
                or np.any((integers < lower) | (integers > upper))):
            raise ValueError("No unique integer response")
        return integers.astype(int)


def parity_inverse(matrix, error, envelope):
    left = np.linalg.pinv(matrix)
    defect = norm(left @ matrix-np.eye(10))
    if defect > 1e-6:
        raise ValueError("Insufficient independent sensors")
    small = np.linalg.svd(matrix, compute_uv=False)[-1]
    if envelope:
        # Bound the Frobenius perturbation of the nonconstant rows.
        small -= np.sqrt(30)*10*error
    if small <= 0:
        raise ValueError("Unresolved inverse")
    radius = np.sqrt(30)*22*error/small+2*defect+1e-8
    return Inverse(matrix, left, radius)


def responses(standard):
    # First response is per unit of the ternary parity change (0, 1 or 2).
    d = (standard.base[:, :, None]-standard.single).reshape(30, 10)
    # Subtract an equal-strength column of a different component.
    w = np.zeros((10, 10))
    for j in range(10):
        k = (j+2) % 6 if j < 6 else (6 if j >= 8 else 8)
        pair = slice(2*(j//2), 2*(j//2)+2)
        w[pair, j] = (d[pair, j]-d[pair, k])/4
    return d/2, MOVES @ w


class Occupations:
    """Read the three neighbour reports. No source occupations enter this constructor."""

    def __init__(self, instrument, *, envelope=False):
        standard = instrument.standard
        self.base = standard.base.ravel()
        error = standard.error+standard.padding()
        parity, count = responses(standard)
        self.parity = parity_inverse(parity, error, envelope)
        # A continuous null direction need not contain any two allowed words.
        codes = POPULATIONS @ count.T
        self.tree = cKDTree(codes)
        distance = self.tree.query(codes, k=2, p=np.inf)[0][:, 1].min()
        self.margin = float(distance-(28 if envelope else 20)*error)
        if self.margin <= 0 or self.parity.radius >= .5:
            raise ValueError("Calibration cannot resolve populations")
        self.error = error
        self.weigh = Weigh(instrument)

    def population(self, phases, extra):
        """One external receiver can cancel a common field term on its contact."""
        if (phases.shape[-1] != 10 or extra.shape != phases.shape[:-1]+(9,)
                or not np.isfinite(phases).all() or not np.isfinite(extra).all()):
            raise ValueError("Incomplete occupation records")
        y = (self.base[:10]-phases) @ (abs(MOVES).T/2)-extra
        distance, index = self.tree.query(y, p=np.inf)
        if np.any(distance > 10*self.error):
            raise ValueError("Unresolved population response")
        return POPULATIONS[index]

    def decode(self, phases, extra):
        """The extra entries are the baseline minus changed phases for the nine moves."""
        if (phases.shape[-1] != 30 or extra.shape != phases.shape[:-1]+(9,)
                or not np.isfinite(phases).all() or not np.isfinite(extra).all()):
            raise ValueError("Incomplete occupation records")
        change = self.base-phases
        h = self.parity.solve(change, 0, 2)
        e = self.population(phases[..., :10], extra)
        if (np.any(h % 2 != abs(e))
                or np.any(abs(h @ self.parity.matrix.T-change) > 22*self.error)):
            raise ValueError("Records exclude the fixed word comparison")
        return (h-e)//2, (h+e)//2


class Weigh:
    """Reconstruct the material contribution from standard readings."""

    def __init__(self, instrument):
        self.total = instrument.standard.scale().total
        self.coefficients = instrument.coefficients()

    def __call__(self, lost, added):
        """The decoded bits say which ordinary modes are empty and opposites filled."""
        if (lost.shape != (10,) or added.shape != (10,)
                or not np.isin([lost, added], (0, 1)).all()):
            raise ValueError("A binary word is required")
        lost, added = lost.astype(int), added.astype(int)
        p = self.coefficients
        mass = [b.scale(.5) for b in p.bare]
        c = p.coupling
        s = self.total
        r = sum((m.scale(int(h)) for m, h in zip(mass, lost+added, strict=True)), Band(0., 0.))
        # Calibrate the off-site contribution from one ordinary reversal.
        v = p.diagonal[0]-product(p.bare[0], Band(1., 1.)+times(c, s.scale(2)-mass[0]))
        cost = r+product(times(c, r), s.scale(2)-r.scale(.5))+v.scale(int(sum(added)))
        for j, (m, ell) in enumerate(zip(mass, p.tilt, strict=True)):
            cost += times(c, times(m, m)).scale(.5*int(added[j]-lost[j]))
            if added[j] and not lost[j]:
                cost += product(c, product(ell, ell))
        return cost
