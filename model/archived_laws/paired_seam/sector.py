"""Exact invariant sectors in the electric basis, before rotating in the clock pairs."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from .cell import weights


@dataclass(frozen=True)
class Law:
    """All coefficients are in units of one port cost. 'repair' gauges stock difference."""

    branch: str = "centre"
    hop: float = 1.0
    imbalance: float = 1.0
    electric: float = 1.0
    loop: float = 1.0
    modulus: int = 13

    def __post_init__(self):
        if self.branch not in ("centre", "repair"):
            raise ValueError("Unknown carrier of seam charge")
        if type(self.modulus) is not int or self.modulus < 7 or self.modulus % 2 == 0:
            raise ValueError("Use odd order with room for both signs of charge three")
        rates = (self.hop, self.imbalance, self.electric, self.loop)
        if not all(np.isfinite(c) and c >= 0 for c in rates):
            raise ValueError("Need finite nonnegative costs")

    def charge(self, block):
        if block not in weights():
            raise ValueError("No such port block")
        _, centre, _ = weights()[block]
        return centre if self.branch == "centre" else 1


class Pair:
    """One fundamental and one dual on a path or a closed face, identity spin transport.

    The two positions and the flux across the cut determine every link by Gauss.
    In an open path the exterior links carry a fixed background, zero by default.
    Remove the reference field cost and the on-site constant 2K.
    """

    def __init__(self, law, block, n, *, closed, same_sign=False, background=0):
        if not isinstance(n, int) or n < (3 if closed else 2):
            raise ValueError("No simple path or face of this size")
        self.n, self.closed, self.block = n, closed, block
        self.law, self.q = law, law.charge(block)
        if type(background) is not int or abs(background) > law.modulus // 2:
            raise ValueError("Expected a centred background reading")
        if closed and background:
            raise ValueError("A face already has a dynamical cut register")
        self.background = background
        self.width = law.modulus if closed else 1
        self.shape = n, n, self.width
        self.size = n * n * self.width
        self.a, self.b, self.cut = np.indices(self.shape).reshape(3, -1)
        links = np.arange(n if closed else n - 1)
        raw = self.cut[:, None] + self.q * (
            (self.a[:, None] <= links).astype(int) - (self.b[:, None] <= links)
        )
        half = law.modulus // 2
        self.flux = (raw + background + half) % law.modulus - half
        self.h = self._operator(same_sign)

    def _operator(self, same_sign):
        law = self.law
        diagonal = float(law.imbalance) * (self.a != self.b)
        diagonal += law.electric * np.sum(self.flux**2 - self.background**2, axis=1) / 2
        rows, cols, values = [], [], []

        def connect(source, target, amplitude):
            rows.extend((source, target))
            cols.extend((target, source))
            values.extend([np.full(len(source), amplitude)] * 2)

        for particle, position in enumerate((self.a, self.b)):
            # An outward step lowers the oriented field by that carrier's charge.
            start = np.flatnonzero((position < self.n - 1) | self.closed)
            shift = self.q if particle == 0 else -self.q
            dest = [self.a[start], self.b[start], self.cut[start]]
            dest[particle] = (position[start] + 1) % self.n
            dest[2] = (dest[2] - shift * (position[start] == self.n - 1)) % self.width
            sign = -1 if particle == 0 or same_sign else 1
            connect(start, np.ravel_multi_index(dest, self.shape), sign * law.hop)

        index = np.arange(self.size)
        if self.closed:
            diagonal += law.loop
            # One plaquette, shifting all its electric readings together.
            target = np.ravel_multi_index(
                (self.a, self.b, (self.cut + 1) % self.width), self.shape
            )
            connect(index, target, -law.loop / 2)
        rows.append(index)
        cols.append(index)
        values.append(diagonal)
        return coo_matrix(
            (np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))),
            shape=(self.size, self.size),
        ).tocsr()

    def ket(self, a, b, cut=0):
        if not (0 <= a < self.n and 0 <= b < self.n and 0 <= cut < self.width):
            raise ValueError("Address or cut outside the sector")
        vector = np.zeros(self.shape, complex)
        vector[a, b, cut] = 1
        return vector.ravel()

    def release(self, source, exposure):
        """Exposure controls the calculation. The detector never receives it."""
        if source.shape != (self.size,) or not abs(np.vdot(source, source) - 1) <= 1e-12:
            raise ValueError("Expected a normalized pair preparation")
        return expm_multiply((-1j * exposure) * self.h, source)

    def endpoints(self, vector):
        """Joint probability by the two opposite local imbalances, including coincidences."""
        return (abs(vector.reshape(self.shape)) ** 2).sum(axis=-1)
