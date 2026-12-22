"""Compare signed phase records. This module has no geometry, solver or generator input."""

from dataclasses import dataclass

import numpy as np

from .....conversion import reciprocal
from .....reader import Band
from ...timing.reader import overlap, ratio
from ..settling.neighbours import product
from ..settling.phase import SHORT_RADIUS, direct, fit


ZERO = Band(0., 0.)
ONE = Band(1., 1.)
MODES = (0, 6, 8)
POWER = 30
LABELS = 13


def intervals(records, *, subdivisions=None):
    if subdivisions is None:
        if any(len(train.sine) != POWER+1 for train in records.values()):
            raise ValueError("Incomplete train")
        return {key: fit(train) for key, train in records.items()}
    if type(subdivisions) is not int or subdivisions <= 0:
        raise ValueError("Need a positive tick subdivision")
    return {key: direct(seq, .008, SHORT_RADIUS).scale(subdivisions)
            for key, seq in records.items()}


def settings(face, settled=False):
    """Address, spin slot, background, additional reversal at the other address."""
    for x in face:
        for i in MODES:
            for name in (("base", "mate", "stars") if settled else ("base", "reverse")):
                yield x, i, name, -1, -1
    for x, y in zip(face, face[1:]+face[:1], strict=True):
        yield x, 6, "base", y, 8
        yield y, 8, "base", x, 6


def synchronized(face, records):
    """Return frequencies expressed in the host's tick, within one preparation."""
    settled = set(records) == set(settings(face, True))
    if (len(face) not in (5, 6) or len(set(face)) != len(face) or face[0] != 0
            or set(records) != set(settings(face, settled))):
        raise ValueError("Incomplete comparison ring")

    def ordinary(x, j):
        return records[x, j, "base", -1, -1]

    # Each edge measures both derivatives of the same interaction term.
    forwards = [ONE]
    rates = []
    for x, y in zip(face, face[1:]+face[:1], strict=True):
        left = ordinary(x, 6)-records[x, 6, "base", y, 8]
        right = ordinary(y, 8)-records[y, 8, "base", x, 6]
        rates.append(ratio(left, right))
        forwards.append(product(forwards[-1], rates[-1]))
    overlap(forwards[-1], ONE)
    reverse = ONE
    for j in reversed(range(1, len(face))):
        reverse = product(reverse, reciprocal(rates[j]))
        forwards[j] = overlap(forwards[j], reverse)
    out = {}
    for j, x in enumerate(face):
        for i in MODES:
            d = ordinary(x, i)
            if settled:
                self_term = d-records[x, i, "mate", -1, -1]
                star = d-records[x, i, "stars", -1, -1]
                hand = d+self_term.scale(1.5)-star.scale(.5)
            else:
                hand = (d+records[x, i, "reverse", -1, -1]).scale(.5)
            out[x, i] = product(hand, forwards[j])
    return out, forwards[:-1]


def change(face, early, later):
    """Hold back two independent hands from the prediction with slot 6."""
    if set(early) != set(later):
        raise ValueError("The clock instruments differ")
    base, first = synchronized(face, early)
    live, second = synchronized(face, later)
    by_slot = {}
    for j in MODES:
        reading = [ratio(live[x, j], base[x, j]) for x in face]
        by_slot[j] = {"local": reading, "mean": sum(reading, ZERO).scale(1/len(face))}
    return {"by_slot": by_slot, "old_rates": first, "new_rates": second}


@dataclass(frozen=True)
class Field:
    centre: np.ndarray
    radius: np.ndarray

    def scaled(self, factor):
        return Field(self.centre*(sum(factor)/2),
                     self.radius*factor.high+abs(self.centre)*(factor.high-factor.low)/2)

    def norm_error(self):
        return float(np.linalg.norm(self.radius, np.inf))


def matrix(records):
    """Recover a real two-step matrix up to a common scalar."""
    if set(records) != {(k, j) for k in range(3) for j in range(LABELS) if k or j}:
        raise ValueError("Need every relative diagonal and both sets of coherences")
    centre = np.zeros((LABELS, LABELS))
    radius = np.zeros_like(centre)
    for (step, j), band in records.items():
        i = (j+step) % LABELS
        v = band.scale(.5) if step else band
        centre[i, j] = centre[j, i] = sum(v)/2
        radius[i, j] = radius[j, i] = (v.high-v.low)/2
    return Field(centre, radius)


def linear(records):
    """Coefficient of the first power of the pure loop generator, in tick units."""
    jump = records[1, 0].scale(-1)
    curvature = records[2, 0].scale(-2)
    price = ratio(records[0, 1], jump)
    return jump+product(curvature, price)


def compare_fields(factor, before, after):
    """Reserve every post-intervention field setting until the forecast is frozen."""
    target = matrix(before).scaled(factor)
    observed = matrix(after)
    gap = abs(target.centre-observed.centre)-target.radius-observed.radius
    return {"largest_excess": float(np.max(gap, initial=0.)),
            "linear_ratio": ratio(linear(after), linear(before)),
            "electric_ratio": ratio(after[0, 6], before[0, 6]),
            "magnetic_ratio": ratio(after[1, 0], before[1, 0])}
