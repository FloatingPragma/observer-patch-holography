"""Exact parity obstruction and optimal ordering of retained report lookups."""

from collections import Counter
from itertools import combinations, permutations, product

import numpy as np

from . import star_gap as a

TARGET = (0, 0, 3, -1, -1, 3, 0)


def test_parity_and_access():
    _, _, s = a.q.source()
    x = a.q.instrument(s)[0]
    v = x, x
    ops = [a.q.contact(s, k) for k in range(7)]
    for active in s.layers[:3]:
        v = a.q.step(s, v, active, ops)
    fields = np.asarray(s.fluxes)
    p = abs(v[0]) ** 2
    words, ix = np.unique(fields, axis=0, return_inverse=True)
    weights = np.bincount(ix.ravel(), weights=p)
    rows = {tuple(w): mass for w, mass in zip(words, weights) if mass > 0}
    assert len(rows) == 24
    assert min(rows.values()) > 0.031
    split = np.array(list(a.classify(s)))[:, 1]
    assert np.array_equal(split[p > 0], (fields[p > 0] == TARGET).all(axis=1))
    parity = [[], []]
    for x, y, z in product((0, 1), repeat=3):
        row = (x, -y, 3 - y, -1, -1, 3 * z, 0)
        assert row in rows
        parity[(x + y + z) % 2].append(row)
    assert TARGET not in parity[0] and parity[1].count(TARGET) == 1
    for i, j in combinations(range(7), 2):
        even, odd = (Counter((row[i], row[j]) for row in group) for group in parity)
        assert even == odd

    def cost(order):
        live = list(rows)
        counts = []
        for i in order:
            if live == [TARGET]:
                break
            counts.append(sum(rows[w] for w in live))
            live = [w for w in live if w[i] == TARGET[i]]
        assert live == [TARGET]
        return counts

    best = cost((5, 2, 0))
    np.testing.assert_allclose(
        best, [1, 0.249781048034, 0.124865843912], rtol=0, atol=6e-13
    )
    assert cost((5, 1, 0)) == best
    assert abs(sum(best) - 1.374646891946) < 6e-13
    for order in permutations(range(7)):
        assert sum(cost(order)) >= sum(best) - 1e-14
