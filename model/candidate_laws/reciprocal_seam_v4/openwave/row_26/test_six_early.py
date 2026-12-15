"""First end-to-end and adjacent same-letter contrasts without delay pooling."""

from itertools import combinations

import numpy as np
from sympy import Matrix, Rational

from . import six_way as s


def test_first_adjacent_match():
    # Fresh copies at each stop. On the initial differences every pair of
    # equal-basis letters has the same statistics under a common rotation.
    # Thus the ordinary basis suffices. Sum its diagonal directly.
    words = np.indices((3,) * 6).reshape(6, -1)
    edges = list(combinations(range(6), 2))
    equal = np.array([words[i] == words[j] for i, j in edges], dtype=np.int64)
    counts = np.stack([(words == j).sum(0) for j in range(3)], axis=1)
    hits = np.zeros((4, len(edges), 15), np.int64)
    for pop in np.unique(counts, axis=0):
        ids = np.flatnonzero((counts == pop).all(1))
        ix = np.arange(729).reshape((3,) * 6)
        swap = {
            (i, j): np.searchsorted(ids, ix.swapaxes(i, j).ravel()[ids])
            for i, j in edges
        }
        # Each numerator starts with entries bounded by 4^3. Seven
        # conjugations cost at most 4^7, well inside signed int32.
        x = np.repeat(np.eye(len(ids), dtype=np.int32)[:, :, None], 15, axis=2)
        for k, links in enumerate(s.PAIRS):
            for edge in links:
                x[:, :, k] = 3 * x[swap[edge], :, k] - x[:, :, k]
        y = np.zeros_like(x)
        for age, links in enumerate(((), (1, 3), (0, 2, 4), (1, 3))):
            for j in links:
                # 2 T (x+iy) T†, using the registered T=(I+i Swap)/(1+i).
                p = swap[j, j + 1]
                a, b = x[p], y[p]
                x, y = x + a[:, p] - b + y[:, p], y + b[:, p] + a - x[:, p]
            assert not np.any(y.diagonal())
            hits[age] += equal[:, ids] @ x.diagonal().T

    # A B suffices if neighbours are not required. At A B A only
    # the central adjacent pair 290 and 481 sees a change.
    assert not np.any(hits[:2])
    assert [e for e, x in zip(edges, hits[2], strict=True) if x.any()] == [
        (0, 4),
        (0, 5),
        (1, 4),
        (1, 5),
    ]
    for j in (0, 1, 3, 4):
        assert not hits[3, edges.index((j, j + 1))].any()
    # The odd-rate change is minus twice the common-basis match change.
    end = -2 * Matrix(hits[2, edges.index((0, 5))]).T / (729 * 2**5)
    odd = -2 * Matrix(hits[3, edges.index((2, 3))]).T / (729 * 2**7)
    assert list(48 * odd) == [
        -9,
        13,
        -4,
        13,
        -37,
        24,
        -4,
        -26,
        10,
        24,
        10,
        26,
        -20,
        2,
        -22,
    ]
    control = s.controls()
    assert (odd * control["null"])[0] == (end * control["null"])[0] == 0
    for key, target, distant in [
        ("fixed_pressure", 0.03394657285371682, 0.046531224320235993),
        ("fixed_score", -0.083349594000359, -0.024258980557941283),
    ]:
        v = control[key]
        assert sum(map(abs, v)) == 1
        slope = (odd * v)[0]
        assert abs(float(slope) - target) < 1e-15
        assert abs(float((end * v)[0]) - distant) < 1e-15
        # +1/2048 against the reference, .000004 per probability.
        assert abs(slope) / 4096 > 2 * Rational(4, 10**6)
