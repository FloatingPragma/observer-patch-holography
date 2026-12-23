"""Spatial filters of the packets received in one regular Hinge patch."""

from collections import deque
from fractions import Fraction as Q
from math import isqrt

import numpy as np


def unfold(screen, centre, radius, *, origin=(0, 0, 0, 0)):
    """Propagate a side colour by cyclic order, giving honeycomb addresses."""
    shifts = ((0, 0), (1, 0), (0, 1))
    found = {centre: (*origin, 0)}
    queue = deque([centre])
    while queue:
        h = queue.popleft()
        x, y, side, turn, depth = found[h]
        for k, j in enumerate(screen.across[h]):
            if depth == radius and j not in found:
                continue
            colour = (turn + k) % 3
            a, b = shifts[colour]
            a, b = (a, b) if side == 0 else (-a, -b)
            label = (x + a, y + b, 1 - side, (colour - int(screen.back[h, k])) % 3)
            if j in found:
                if label != found[j][:4]:
                    raise ValueError("Inconsistent colour or address on a circuit")
            else:
                found[j] = (*label, depth + 1)
                queue.append(j)
    if len({v[:3] for v in found.values()}) != len(found):
        raise ValueError("Honeycomb chart overlaps itself")
    if len(found) != 1 + 3 * radius * (radius + 1) // 2:
        raise ValueError("Incomplete patch")
    return found


def align(screen, found, signs):
    """Carry each frame along the first path, then check every remaining edge."""
    frame = {next(iter(found)): 1}
    conflicts = 0
    for i, (x, _, side, turn, _) in found.items():
        for k, j in enumerate(screen.across[i]):
            if j not in found:
                continue
            pattern = -1 if (k + turn) % 3 == 2 and x % 2 else 1
            if side:
                pattern *= -1
            required = frame[i] * pattern * int(signs[i, k])
            if frame.setdefault(j, required) != required:
                conflicts += 1
    return frame, conflicts // 2


def weights(i, j):
    """Twice the cosine on five characters. The last three check the dispersion."""
    third = (2, -1, -1)
    fourth = (2, 0, -2, 0)
    return (
        third[(i - j) % 3],
        fourth[(i + j) % 4],
        2,
        2 * (-1) ** (i % 2),
        third[i % 3],
    )


class Patch:
    def __init__(self, screen, centre, horizon, first):
        # The positive launch makes the outgoing signs opposite the incoming ones.
        chart = unfold(screen, centre, horizon + 6)
        signs = -np.sign(first).astype(np.int8)
        if not signs[list(chart)].all():
            raise ValueError("Missing sign calibration")
        frame, self.conflicts = align(screen, chart, signs)
        self.ids = np.array(list(chart))
        index = {v: i for i, v in enumerate(self.ids)}
        self.legs = screen.back[self.ids]
        self.other = np.array(
            [[index.get(j, 0) for j in screen.across[h]] for h in self.ids]
        )
        self.signs = signs[self.ids].astype(object)
        # Discarded exterior values never enter the interior phase calculation.
        # For moments, extend the finite contrast by zero through six more hops.
        self.signs[~np.isin(screen.across[self.ids], self.ids)] = 0
        self.active = np.array([v[2] == 0 for v in chart.values()])
        self.moment_forms = np.zeros((4, len(chart)), dtype=object)
        coarse = []
        ring = []
        for h, (x, y, side, _, depth) in chart.items():
            if side or x % 2 or y % 2:
                continue
            i, j = x // 2, y // 2
            g = frame[h] * (-1) ** ((i + j) % 2)
            w = g * weights(i, j)[0]
            self.moment_forms[:, index[h]] = (w, w * i * i, w * i * j, w * j * j)
            if depth <= horizon + 2:
                coarse.append((index[h], tuple(g * w for w in weights(i, j))))
            if depth == 4:
                ring.append((h, g))
        if len(ring) != 6:
            raise ValueError("Need the six coarse neighbours")
        self.ring = ring
        ids, rows = zip(*coarse, strict=True)
        self.pick = np.array(ids)
        self.forms = np.array(rows, dtype=object).T

    def forecast(self, means, t):
        """Raw sum forecast for t+4 using only receipts through t+2."""
        h = self.ids[0]
        outer = sum(g * means[t, j] for j, g in self.ring)
        base = (
            12 * means[t + 2, h]
            - 102 * means[t, h]
            + 972 * means[t - 2, h]
            - 6561 * means[t - 4, h]
        )
        return base - 16 * outer, base

    def previous(self, words):
        """Three times the normalized inverse. Only interior rows will be read."""
        pulled = self.signs * words[self.other, self.legs]
        return 2 * pulled.sum(axis=1)[:, None] - 3 * pulled

    def incoming(self, m):
        return -(self.signs * m[self.other]).sum(axis=1)

    def spectrum(self, words):
        m = words.sum(axis=1)
        b = self.shift(m)
        f = self.forms @ m[self.pick]
        g = self.forms @ b[self.pick]
        return (
            3 * f[0] + g[0],
            3 * f[0] - g[0],
            3 * (2 * f[1] + g[1]),
            3 * (2 * f[1] - g[1]),
            *f[2:],
        )

    def read(self, words):
        """One even cut. Drop the unknown common gain, including raw growth."""
        now = self.spectrum(words)
        past = self.spectrum(self.previous(self.previous(words)))
        reference = now[0]
        if not reference:
            raise ValueError("No constant reference")
        # First character has 3*F as its mixed signal, second has 6*F.
        # Each branch carries half the zeroth moment of the unit launch.
        factors = (1, 1, Q(1, 2), Q(1, 2), 3, 3, 3)
        return tuple(
            (Q(a, reference) * scale, Q(b, 9 * reference) * scale)
            for a, b, scale in zip(now, past, factors, strict=True)
        )

    def shift(self, m):
        return self.incoming(self.incoming(m)) + 3 * m

    def moments(self, words, cubic=True):
        """One component of the incident field. No inverse, clock or frequency input."""
        m = words.sum(axis=1)
        b = self.shift(m)
        if cubic:
            density = 54 * m + 27 * b - self.shift(self.shift(b))
        else:
            density = 3 * m + b
        norm, *terms = self.moment_forms @ density
        if not norm:
            raise ValueError("No constant reference")
        return tuple(Q(v, norm) for v in terms)


def elapsed(first):
    """Use a single diagonal moment to recover the number of paired exchanges."""
    value = 27 * first / 2
    if value <= 0 or value.denominator != 1:
        raise ValueError("Nonintegral or nonpositive squared interval")
    n = isqrt(value.numerator)
    if n * n != value:
        raise ValueError("Not a square")
    return n
