"""Inputs only. Both routes use the full sphere, fresh draws after the opening."""

import numpy as np

from ..chime import ports
from ..unison_knot.circuit import detour, returning

SEED = detour.SEED
SITES = [6, 13]
ORIGIN = np.eye(5, dtype=complex)[3]
Q = ports.Q[0] @ ORIGIN
WEIGHT = float(Q[3].real)
ZERO = (ORIGIN - Q) / np.sqrt(1 - WEIGHT)
ONE = Q / np.sqrt(WEIGHT)
RAYS = {"cos": (ZERO + ONE) / np.sqrt(2), "sin": (ZERO + 1j * ONE) / np.sqrt(2)}


class Detector:
    def __init__(self, k, probes):
        self.first = np.random.default_rng([SEED, 638])
        self.later = np.random.default_rng([202612735, k])
        self.probes = probes

    def random(self, n):
        if self.first is not None:
            draw = self.first.random(n)
            self.first = None
            return draw
        draw = self.later.random(n)
        if self.probes is not None:
            if n != 4:
                raise ValueError("unexpected number of reads")
            draw[[0, 2]] = self.probes
            self.probes = None
        return draw


class Opening(returning.Opening):
    """Use the ballot, loads and signs of the Knot detour only."""

    def __init__(self, route, angle, polarity, k, probes):
        super().__init__(f"{route}-128", None)
        self.angle, self.polarity = angle, polarity
        self.index, self.probes = k, probes

    def source(self, seed):
        if seed == [SEED, 638]:
            return Detector(self.index, self.probes)
        return super().source(seed)

    def normal(self, *, size):
        first = self.first
        second = self.second
        raw = super().normal(size=size)
        if size != (2, 30) or not (first or second):
            return raw
        x = np.zeros(30)
        d = np.sign(raw[0] - raw[1]) * np.sqrt(3) * 2 * np.pi
        reserve = np.ones(30)
        if first:
            x[[22, 15, 11]] = [3, -3, 1.5]
        else:
            path = detour.LONG if self.long else detour.SHORT
            for a, b in zip(path, path[1:]):
                reserve[detour.contacts().index(tuple(sorted((a, b))))] = 3
            d[15] = np.sqrt(12 * np.pi**2 + 1)
            d[[22, 24]] = -np.sqrt(3) * self.angle
            x[[22, 24]] = self.polarity
        scale = 1 - reserve / (x**2 + d**2)
        if not (scale > 0).all():
            raise ValueError("inaccessible preparation")
        return np.array([x + d, x - d]) * np.sqrt(scale / 6)


def settings(route, angle, polarity, mode, k, probes, control):
    def instrument(write, site):
        if write == 2 and site in SITES and mode != "native":
            return RAYS[mode]

    draw = Opening(route, angle, polarity, k, probes)
    return dict(source=draw.source, instrument=instrument, control=control)
