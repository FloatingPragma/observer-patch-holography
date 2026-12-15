"""Forecast two steady scores from ordinary pair matches at counts 3 and 5."""

from functools import lru_cache

import numpy as np
from sympy import Matrix, Rational, zeros

from . import six_way as s, steady_window as w

# A row is the mean of a pair's rate and its reflected partner's rate.
# At 3 use the same four rows for both targets. At 5 use six per target.
EARLY = ("03", "04", "14", "23")
LATE = (("02", "04", "05", "13", "14", "23"), ("03", "05", "12", "13", "14", "23"))


@lru_cache(maxsize=6)
def matches(stop):
    """Exact response of the 15 same-basis comparisons, ordered as s.EDGES."""
    if stop not in range(6):
        raise ValueError("choose a stop from 0 to 5")
    # At most 12 turns. The coefficient 1-norm grows by at most 4 per
    # turn and each trace is bounded by 729 * 4**3, safely inside int64.
    obs = np.zeros((2, 720, 15), dtype=np.int64)
    for n, (i, j) in enumerate(s.EDGES):
        perm = list(range(6))
        perm[i], perm[j] = j, i
        obs[0, w.LOC[tuple(perm)], n] = 1
    # The identity in (I + Swap)/4 vanishes against every launch contrast.
    scale = 4 * 729
    for layer in reversed(range(stop)):
        for edge in (1, 3) if layer % 2 == 0 else (0, 2, 4):
            obs = w.twice(obs, edge)
            scale *= 2
    traces = s.effects().astype(np.int64)
    assert not np.any(traces @ obs[1])
    return Matrix(traces @ obs[0]).T / scale


@lru_cache(maxsize=1)
def decoder():
    """Two rows mapping 30 reference-subtracted rates (3 then 5) to o, Q."""
    m = matches(3).col_join(matches(5))
    rows = []
    for target, late in zip((0, 3), LATE, strict=True):
        pool = zeros(10, 30)
        for k, pair in enumerate(EARLY + late):
            i, j = map(int, pair)
            for edge in ((i, j), (5 - j, 5 - i)):
                pool[k, 15 * (k >= len(EARLY)) + s.EDGES.index(edge)] += Rational(1, 2)
        weights = (pool * m).T.gauss_jordan_solve(s.steady().row(target).T)[0]
        rows.append(weights.T * pool)
    return Matrix.vstack(*rows)
