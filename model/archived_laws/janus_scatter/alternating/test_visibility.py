"""Cross-check the exterior trip calculation by full contact transfer."""

from collections import Counter
from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from . import visibility
from .. import law, reader


def signs(near, first, tag):
    """Evolve all contacts with the service's sign operation."""
    wiring = reader.wiring(near)
    words = [[0]*3 for _ in near]
    h, k = divmod(first, 3)
    peer, back = wiring[h][k]
    words[peer][back] = tag
    result = [words]
    for _ in range(11):
        inputs = reader.cross(words, wiring)
        words = [law.alternate(triple) for triple in inputs]
        result.append(words)
    return np.array(result)


def through(near, first, active):
    """For every pair of dates, include trips with arbitrarily many returns.

    Each row is a receiving slot, each column is a starting publication.
    The third result marks paths through any changed turn probability.
    """
    across = np.array([3*j+k for row in reader.wiring(near) for j, k in row])
    plus, minus = [np.roll(np.arange(240).reshape(-1, 3), d, axis=1).ravel()
                   for d in (-1, 1)]
    for start in range(11):
        weights = np.array([np.eye(240, dtype=np.int64)]*2)
        changed = np.zeros((240, 240), dtype=bool)
        for end in range(start+1, 12):
            weights = weights[:, across]
            changed = changed[across]
            yield start, end, weights, changed
            if end == 1:
                route = np.where(np.arange(240)//3 == first//3, minus, plus)
                weights = weights[:, route]
            else:
                p = (1+2*active[:, end-1]).repeat(3, axis=1)[:, :, None]
                weights = weights[:, plus]*p + weights[:, minus]*(4-p)
                changed = changed[plus] | changed[minus] | ((p[0] != p[1]) & (weights[0] > 0))


@pytest.mark.parametrize("first,counts", [
    (0, (40, 27, 13)), (1, (35, 24, 21)), (2, (40, 28, 12)), (9, (44, 28, 8))
])
def test_direct_records(first, counts):
    near = law.network.levels()[1][0].across.tolist()
    rows = list(visibility.classify(near, first))
    assert Counter(row[1] for row in rows) == dict(zip(("direct", "weak", "equal"), counts))
    histories = np.array([signs(near, first, t) for t in (-1, 1)])
    for h, kind, _, _, costs in rows:
        local = histories[:, :, [h, *near[h]]]
        assert (kind == "direct") == bool(np.any(local[0] != local[1]))
        if costs is not None:
            # (sqrt(a)+sqrt(b))^2 < 8 * gap^2, tested without rounding.
            a, b = costs
            gap = Fraction(371, 1000000)
            rest = 8*gap**2 - a - b
            assert rest > 0 and rest**2 > 4*a*b
    silent = set()
    for h, kind, *_ in rows:
        if kind == "equal":
            slots = [3*x+k for x in (h, *near[h]) for k in range(3)]
            silent.update(product(slots, repeat=2))
    ii, jj = np.array(sorted(silent)).T
    located = set()
    for s, t, w, marked in through(near, first, histories.any(axis=3)):
        assert not marked[ii, jj].any()
        for h, kind, key, delta, _ in rows:
            if kind != "weak" or key[:2] != (t-s, s):
                continue
            _, _, a, b, d, e = key
            j = 3*a+near[a].index(b)
            i = 3*e+near[e].index(d)
            assert Fraction(int(w[0, i, j]-w[1, i, j]), 4**(t-s-1-int(s == 0))) == delta
            assert delta != 0
            located.add(h)
    assert len(located) == counts[1]


def test_rotations():
    near = law.network.levels()[1][0].across.tolist()
    assert list(visibility.representatives(near)) == [(i, 60) for i in (0, 1, 2, 9)]
