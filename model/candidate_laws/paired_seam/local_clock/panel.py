"""One measured mode and its dual, with every occupation and permitted electric field.

The unitary outside the contacts is a local detector setting. Inside, all homes
use the same conversion law. The frame on every enrolled link is the identity.
"""

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.spatial.transform import Rotation

from ...reciprocal_seam_v5.spheres import preparation
from ..cell import corner, weights
from ..sector import Law


@dataclass(frozen=True)
class Layout:
    homes: tuple[int, ...]
    parent: tuple[int, ...]  # 1..n-1 link to a preceding home in the list
    ring: bool = False

    def links(self):
        n = len(self.homes)
        if not (2 <= n <= 5 and len(set(self.homes)) == n and len(self.parent) == n - 1):
            raise ValueError("Expected two to five distinct homes on the small panel")
        links = tuple(enumerate(self.parent, 1))
        if not all(0 <= j < i for i, j in links):
            raise ValueError("Invalid tree")
        if self.ring:
            if self.homes != corner(1, 0) or self.parent != (0, 1, 2, 3):
                raise ValueError("The magnetic term needs the native oriented face")
            links += ((0, n - 1),)
        graph = preparation(1)["neighbors"]
        if not all(0 <= x < len(graph) for x in self.homes) or not all(
            self.homes[y] in graph[self.homes[x]] for x, y in links
        ):
            raise ValueError("Contact missing on the level-one wiring")
        return links


STAR = Layout((0, 16, 3, 4), (0, 0, 0))
PENTAGON = Layout((0, 16, 12, 8, 4), (0, 1, 2, 3), True)


class Panel:
    """A full fermion calculation in the chosen active subspace.

    Electric flux on child -> parent is subtree divergence after removing
    the contribution of the optional chord. The initial measure is uniform
    over valid words, before the first local count.
    """

    def __init__(self, layout, block, law=Law(), *, conversion=1.0, same_sign=False, offsets=None):
        links = layout.links()
        self.layout = layout
        self.links = links
        self.law = law
        self.n = n = len(layout.homes)
        cost, _, _ = weights()[block]
        self.costs = np.full(n, float(cost))
        if offsets is not None:
            self.costs += offsets
        self.conversion = conversion
        self.q = q = law.charge(block)
        m = law.modulus
        if any((q * k) % m == 0 for k in range(1, n + 1)):
            raise ValueError("This basis requires zero net stock difference")
        width = m if layout.ring else 1
        self.width = width
        words = [i for i in range(1 << (2 * n))
                 if (i & 0x5555).bit_count() == (i & 0xAAAA).bit_count()]
        self.size = size = len(words) * width
        word = np.repeat(words, width)
        cut = np.arange(size) % width
        index = {x: j * width for j, x in enumerate(words)}
        bits = ((word[:, None] >> np.arange(2 * n)) & 1).reshape(size, n, 2)
        self.z = bits.sum(axis=2) - 1
        self.stock = stock = bits[:, :, 0] - bits[:, :, 1]
        demand = q * stock
        demand[:, 0] -= cut
        demand[:, -1] += cut
        raw = np.empty((size, len(links)), dtype=int)
        for i, j in reversed(links[:n - 1]):
            raw[:, i - 1] = demand[:, i]
            demand[:, j] += demand[:, i]
        if layout.ring:
            raw[:, -1] = cut
        self.fields = (raw + m // 2) % m - m // 2
        diagonal = law.imbalance * np.sum(stock**2, axis=1) / 2
        diagonal += law.electric * np.sum(self.fields**2, axis=1) / 2
        def move(src, mask, shift, coefficient):
            base = np.array([index[int(w) ^ mask] for w in word[src]], dtype=int)
            dst = base + (cut[src] + shift) % width
            forward = coo_matrix((coefficient, (dst, src)), shape=(size, size)).tocsr()
            return forward + forward.T

        self.hops = []
        for x, y in links:
            parts = []
            for dual in (0, 1):
                i, j = 2 * x + dual, 2 * y + dual
                src = np.flatnonzero((bits[:, x, dual] == 1) & (bits[:, y, dual] == 0))
                # Jordan-Wigner sign of the intervening occupied modes.
                lo, hi = sorted((i, j))
                parity = bits.reshape(size, -1)[src, lo + 1:hi].sum(axis=1) % 2
                sign = 1 if dual and not same_sign else -1
                shift = (q if dual else -q) if x == 0 else 0
                parts.append(move(src, (1 << i) | (1 << j), shift, sign * (1 - 2 * parity)))
            self.hops.append(sum(parts))
        self.transport = law.hop * sum(self.hops) + diags(diagonal)
        if layout.ring:
            self.magnetic = move(np.arange(size), 0, 1, np.full(size, -law.loop / 2))
            self.magnetic += diags(np.full(size, float(law.loop)))
            self.transport += self.magnetic
        # a† b† on adjacent modes has positive sign on an empty pair.
        self.creation = []
        for x in range(n):
            src = np.flatnonzero(self.z[:, x] == -1)
            dst = [index[int(w) | (3 << (2 * x))] for w in word[src]] + cut[src]
            self.creation.append(coo_matrix(
                (np.ones(len(src)), (dst, src)), shape=(size, size)
            ).tocsr())
        self.h = self.transport + diags(self.z @ self.costs)
        for add in self.creation:
            self.h += conversion * (add + add.T)
        self.same_sign = same_sign

    def axes(self, site, delays):
        """Columns of observables for isolated local pulses, before propagation."""
        generator = np.array([self.conversion, 0, self.costs[site]])
        pulses = Rotation.from_rotvec(2 * np.outer(delays, generator))
        return pulses.as_matrix()[:, :, 2].T

    def operators(self, site):
        plus = self.creation[site]
        return plus + plus.T, -1j * (plus - plus.T), diags(self.z[:, site].astype(float))

    @cached_property
    def eigensystem(self):
        if self.size > 600:
            raise ValueError("Use the number sectors for the large face")
        return np.linalg.eigh(self.h.toarray())

    def direct(self, sender, receiver, elapsed):
        """Full Hamiltonian, including conversion. No symmetry reduction."""
        energies, vectors = self.eigensystem
        u = (vectors * np.exp(-1j * elapsed * energies)) @ vectors.T
        initial = self.operators(sender)
        final = self.operators(receiver)
        products = [[np.vdot(y @ u, (x.T @ u.T).T) for x in initial] for y in final]
        return np.real(products) / self.size

    def joint(self, sender, receiver, elapsed, first, last):
        """Joint probability of two local counts by direct projection on all three values."""
        energies, vectors = self.eigensystem
        middle = (vectors * np.exp(-1j * elapsed * energies)) @ vectors.T

        def detector(home, delay):
            x, _, z = self.operators(home)
            gate = self.costs[home] * z + self.conversion * x
            rate = np.hypot(self.costs[home], self.conversion)
            even = (z @ z).toarray()
            return (np.eye(self.size) + (np.cos(rate * delay) - 1) * even
                    - 1j * np.sin(rate * delay) * gate.toarray() / rate)

        unitary = detector(receiver, last) @ middle @ detector(sender, first)
        tags = np.eye(3)[self.z + 1]
        return tags[:, receiver].T @ (abs(unitary) ** 2) @ tags[:, sender] / self.size

    def count_table(self, origin, owner, elapsed, send, read, *, response=None):
        """Nine signed correlations. Only counts zero and two contribute nonzero products."""
        x, y = self.layout.homes.index(origin), self.layout.homes.index(owner)
        if response is None:
            response = self.direct(x, y, elapsed)
        return self.axes(y, -np.asarray(read)).T @ response @ self.axes(x, send)
