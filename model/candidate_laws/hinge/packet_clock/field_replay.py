"""Exact recurring field and blind phase comparisons from single Hinge releases."""

from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np

from .. import law
from ..analysis import hops
from ..run import targets
from ..screen import Screen
from ..three_regions import rotation
from .field import Patch
from .propagation import launches, release, toggle

LINKS = {4: (1022, 1023), 5: (4095, 4092)}
COSINES = (Q(1), Q(-1, 3), Q(7, 9), Q(-1, 9))


def phase(c, n):
    a, b = 1, c
    for _ in range(1, n):
        a, b = b, 2 * c * b - a
    return b, a


def combined(symbol, n):
    """Average of the two branches without square roots."""
    # T_0 = 1, T_1 = (3+2b)/9, b^2 = 6-symbol.
    a, b, c, d = 1, 0, Q(1, 3), Q(2, 9)
    for _ in range(1, n):
        a, b, c, d = (
            c,
            d,
            Q(6 * c + 4 * (6 - symbol) * d, 9) - a,
            Q(6 * d + 4 * c, 9) - b,
        )
    return c, a


def prediction(n):
    return tuple(phase(c, n) for c in COSINES) + tuple(
        combined(t, n) for t in (6, -2, 0)
    )


def unit(c, reading):
    x, y = reading
    return x * x + (y - c * x) ** 2 / (1 - c * c)


def infer(pair, limit):
    found = [n for n in range(1, limit + 1) if phase(COSINES[1], n) == pair]
    if len(found) != 1:
        raise ValueError("Unresolved appointment")
    return found[0]


def run(s, seed, rule, steps, perm, blank=False):
    """Pilot first words set the apparatus. Both comparisons use the new run."""
    h, j = LINKS[s.level]
    target = targets(s, rule)
    digest = sha256()
    first = release(s, law.opening(s, seed), target, False, 1, digest)
    base = -np.sign(first[0]).astype(np.int8)
    rotated = base.ravel()[perm]
    setup = base * rotated * rotated.ravel()[perm]
    opening = (
        setup
        if blank
        else toggle(s, setup, h, int(np.flatnonzero(s.across[h] == j)[0]))
    )
    book = release(s, opening, target, False, steps, digest)
    # Independent replay, from the same opening on the same wiring.
    signs, _, counts = law.settle(s, opening, target)
    state = law.start(s, counts.astype(object))
    for row in book:
        state = law.step(s, signs, state)
        assert np.array_equal(state, row)
    observed = launches(s, book)
    assert np.flatnonzero(observed != 3).tolist() == ([] if blank else sorted((h, j)))
    assert np.array_equal(-np.sign(book[0]), setup)
    return book, digest.hexdigest()


def compare(book, patch, perm, reference):
    here = 3 * patch.ids[:, None] + np.arange(3)
    there = here
    for _ in range(reference):
        there = perm.ravel()[there]
    assert not np.intersect1d(here, there).size
    readings = []
    for row in book[1::2]:
        signal = row.ravel()[here] - row.ravel()[there]
        readings.append(patch.read(signal))
    return readings
