"""Integer orbit certificate for isolated electrostatic degeneracy."""

from collections import Counter

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.clock_pair.shield import (
    drive,
)


def orbit(i, j):
    # The D6 orbit consists of permutations and overall reversal of
    # (i, j, -i-j). The largest absolute entry is the sum of the others.
    return tuple(sorted([abs(i), abs(j), abs(i + j)])[:2])


def translated(r):
    i, j = r
    for u, v in drive.U:
        yield (i + int(u), j + int(v)), i * int(v) - j * int(u)


def laplacian(E, i, j):
    return 6 * E[i, j] - sum(E[s] for s, _ in translated((i, j)))


def tangent(E, i, j):
    return sum(det * E[s] for s, det in translated((i, j)))


def contrast(E):
    return -2 * E[0, 0] + 8 * E[0, 1] - 7 * E[0, 2] + E[2, 2]


class Formal:
    """A different basis vector for every displacement class."""

    def __init__(self):
        pairs = sorted({orbit(i, j) for i in range(-9, 10) for j in range(-9, 10)})
        self.vectors = dict(zip(pairs, np.eye(len(pairs), dtype=np.int64), strict=True))

    def __getitem__(self, r):
        return self.vectors[orbit(*r)]


def test_formal_prices():
    E = Formal()
    K = np.array(
        [[drive.potential(E, x, y) for y in drive.POINTS] for x in drive.POINTS]
    )
    np.testing.assert_array_equal(K, K.swapaxes(0, 1))
    assert len(set(map(tuple, drive.POINTS))) == 16

    def inventory(i, j):
        q = np.array([1] * 4 + [-3, 1, 1, 1, 1, 1] * 2)
        q[i] = q[j] = -3
        assert q.sum() == 0
        return q

    ad, ac, bd, bc = [inventory(*pair) for pair in [(0, 3), (0, 2), (1, 3), (1, 2)]]
    for i, (left, right) in enumerate([(bd, ad), (ad, ac)]):
        m, d = drive.orders(i)
        np.testing.assert_array_equal(m - d, left)
        np.testing.assert_array_equal(m + d, right)

    def cost(q):
        return np.einsum("i,ijk,j->k", q, K, q)

    F = contrast(E)
    np.testing.assert_array_equal(cost(ad) - cost(bd), -8 * F)
    np.testing.assert_array_equal(cost(ac), cost(bd))
    np.testing.assert_array_equal(
        cost(bc) - cost(ac), 8 * (F + 4 * (E[0, 1] - E[1, 1] - laplacian(E, 0, 1)))
    )
    np.testing.assert_array_equal(
        -3 * F,
        tangent(E, 1, 2)
        + laplacian(E, 1, 2)
        + 2 * laplacian(E, 0, 2)
        - laplacian(E, 1, 1)
        - 6 * laplacian(E, 0, 1),
    )


def test_walk_certificate():
    """Exact path counts and the nonzero terminal term at finite walk cutoff."""
    counts = Counter({(0, 0): 1})
    E = Counter()
    for n in range(21):
        assert tangent(counts, 1, 2) == 0
        following = Counter()
        for r, m in counts.items():
            for s, _ in translated(r):
                following[s] += m
        # E represents 6^(n+1) times the truncated, unshifted potential.
        E = Counter({r: 6 * E[r] + counts[r] for r in counts.keys() | E.keys()})
        assert 3 * contrast(E) == (
            following[1, 2]
            + 2 * following[0, 2]
            - following[1, 1]
            - 6 * following[0, 1]
        )
        counts = following
