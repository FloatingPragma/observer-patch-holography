"""Exact causal cone for the compact alternating quartet. No four-stock truncation."""

from functools import lru_cache
from itertools import combinations

import numpy as np

from ...dynamics import RATE as G
from .unit import cis


@lru_cache(None)
def gate(delta, layer):
    d = delta / 216
    w = np.sqrt(G * G + d * d)
    scale = cis(w).imag / w
    phase = cis(-G)
    stay = phase * cis(-d) * (cis(w).real + 1j * d * scale)
    move = phase * cis((2 * layer + 1) * d) * (1j * G * scale)
    return stay, move


def address(arm, x):
    return 4 * x + arm


def edges(t):
    for parity in (0, 1):
        for x in range(parity, 2 * t, 2):
            for arm in range(4):
                yield address(arm, x), address(arm, x + 1), parity, False
    yield 0, 1, 1, True
    yield 2, 3, 1, True
    yield 1, 2, 2, True


class Cone:
    """One lower and an alternating colour triple. Only one record per unordered triple."""

    def __init__(self, horizon):
        self.n = 4 * (2 * horizon + 1)
        n = self.n
        self.cc = np.array(list(combinations(range(n), 3)), dtype=np.int16)
        self.number = np.full((n, n, n), -1, np.int32)
        self.number[tuple(self.cc.T)] = np.arange(len(self.cc))
        self.count = len(self.cc)
        self.flat_size = n * self.count
        self.all = np.arange(n)
        self.coordinates = np.arange(n)
        self.core = self.coordinates % 4

    def launch(self, lower_arm):
        v = np.zeros(self.flat_size, complex)
        c = tuple(j for j in range(4) if j != lower_arm)
        v[lower_arm * self.count + self.number[c]] = 1
        return v

    def outward(self, a, b, core):
        if core:
            return self.core > b - 1
        return (self.core == a % 4) & (self.coordinates >= b)

    def act(self, v, a, b, r, core):
        # Enumerate blocks with either a occupied and b empty, or a colour at a.
        out = self.outward(a, b, core).astype(np.int16)
        cc = self.cc
        has_a = (cc == a).any(axis=1)
        has_b = (cc == b).any(axis=1)
        free = np.flatnonzero(~(has_a | has_b))
        both = np.flatnonzero(has_a & has_b)
        # A colour-colour block has the alternating sign. Invalid duplicates have zero amplitude.
        z = v.reshape(self.n, self.count)
        z[:, both] *= -1j
        # Lower against vacancy. The far side initially holds only colours.
        left = a * self.count + free
        right = b * self.count + free
        f = -out[cc[free]].sum(axis=1)
        turn(v, left, right, 6 * f + 9, r)
        # One colour goes from a to b. Passing a second colour reverses the sign.
        ca = np.flatnonzero(has_a & ~has_b)
        old = cc[ca]
        moved = old.copy()
        moved[moved == a] = b
        sg = 1 - 2 * (((old > a) & (old < b)).sum(axis=1) % 2)
        cb = self.number[tuple(np.sort(moved, axis=1).T)]
        q = -out[old].sum(axis=1)
        # Colour against lower, changing f by -4.
        turn(v, b * self.count + ca, a * self.count + cb, -8 * (q + 3) + 16, r, sg)
        # Colour against vacancy. Omit the two sites where the lower may not be.
        lowers = self.all[(self.all != a) & (self.all != b)]
        ix = lowers[:, None] * self.count
        f = 3 * out[lowers, None] + q[None, :]
        turn(v, ix + ca, ix + cb, 1 - 2 * f, r, np.broadcast_to(sg, f.shape))

    def sweep(self, v, t, rem=0):
        for edge in edges(t):
            self.act(v, *edge)
        if rem:
            v *= np.exp(-1j * rem * self.squares() / 108)
        return v

    def squares(self):
        # Sum of squared balanced cut fluxes = -sum over charge pairs of q_i q_j times distance.
        x = self.all // 4
        d = np.where(
            self.core[:, None] == self.core,
            abs(x[:, None] - x),
            x[:, None] + x + abs(self.core[:, None] - self.core),
        )
        a, b, c = self.cc.T
        return (
            3 * (d[:, a] + d[:, b] + d[:, c]) - (d[a, b] + d[a, c] + d[b, c])
        ).ravel()

    def separated(self, v, lower_arm):
        """Orientation fixed by increasing arm number. Retain only one stock per arm."""
        n = self.n // 4
        a, b, c = (self.all[j::4] for j in range(4) if j != lower_arm)
        labels = np.array(np.meshgrid(a, b, c, indexing="ij"))
        signs = np.ones((n, n, n))
        for i, j in combinations(range(3), 2):
            signs *= np.where(labels[i] > labels[j], -1, 1)
        col = self.number[tuple(np.sort(labels, axis=0))]
        return v.reshape(self.n, self.count)[self.all[lower_arm::4]][:, col] * signs


def turn(v, left, right, delta, r, sg=1):
    for value in np.unique(delta):
        take = delta == value
        a, b = left[take], right[take]
        sign = sg if np.isscalar(sg) else sg[take]
        u, m = gate(int(value), r)
        w, h = gate(-int(value), r)
        x, y = v[a], v[b]
        v[a] = u * x + sign * h * y
        v[b] = w * y + sign * m * x


def run(horizon, lower_arm=1):
    c = Cone(horizon)
    v = c.launch(lower_arm)
    for t in range(1, horizon + 1):
        c.sweep(v, t)
        assert abs(np.vdot(v, v) - 1) < 2e-11
    return c.separated(v, lower_arm)
