"""A collective projective comparator in the tensor product, with exact input overlaps."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.scatter import radii

JOURNAL = (
    Path(__file__).parents[2]
    / "research/holography/common/settled/inclusion/journal.json"
)
PIN = "4117ce5aeb6183becffd1e315228da209059f4b7690c091974ff65b948cb908d"
ETA = (0, 0, 19, 7, 30, 2, 24, 18)


def delivery(route):
    # Gaussian numerators, omitting sqrt(2) at launch and 2 per turn.
    x = np.zeros((8, 3), dtype=object)
    for j in range(3):
        x[2 * j, j] = 1
        x[2 * j + 1, j] = 1 if j == 2 else -1
    y = 0 * x
    path = radii.path
    seq = radii.BALANCED[route]
    assert len(seq) == 54
    assert path.HOMES == (782, 777, 730, 731, 728, 776, 729, 550)
    for k in (*seq, 0, 2, 4, 6):
        i, j = map(path.HOMES.index, path.EDGES[k])
        perm = np.arange(8)
        perm[[i, j]] = [j, i]
        a, b = x + y, x - y
        x, y = a + b[perm], a[perm] - b
    return x, y


def test_delivered_overlap():
    # The two shutters are disjoint banks, serialized up to a common phase.
    x, y = (
        np.hstack(c) for c in zip(delivery("centre"), delivery("plus"), strict=True)
    )
    den = 2 * (1 << 116)
    real = x.T @ x + y.T @ y
    imag = x.T @ y - y.T @ x
    p = np.array([[3, 1, 0], [1, 3, 0], [0, 0, 3]], dtype=object)
    q = np.array([[1, -1, 0], [-1, 1, 0], [0, 0, -1]], dtype=object)
    eye = 4 * np.eye(3, dtype=object)
    assert np.array_equal(real * 4, den * np.block([[eye, p], [p.T, eye]]))
    assert np.array_equal(imag * 4, den * np.block([[0 * eye, q], [-q.T, 0 * eye]]))
    assert np.array_equal(p * p - q * q, np.diag([8, 8, 8]))
    assert np.array_equal(p * q, [[3, -1, 0], [-1, 3, 0], [0, 0, -3]])


def test_exact_journal():
    raw = JOURNAL.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    assert data["polar_resolution"] == 1 << 24
    cuts = [(0, 0)] + [tuple(F(v, 1 << 24) for v in row) for row in data["admitted"]]
    a, b = cuts[-1]
    wait = (1 - a) * (1 - b)
    # One copy cannot hide the overlap of D on centre and B on plus.
    assert wait < F(1, 8)
    # Positive effects for every disclosed letter and slot. Count rank.
    used = 0
    for ((old_c, old_p), (c, p)), e in zip(pairwise(cuts), ETA, strict=True):
        u, v = c - old_c, p - old_p
        assert u > 0 and v >= 0 and u * v >= F(e, 200) ** 2
        used += 3 * (1 + int(u * v > F(e, 200) ** 2))
    s = F(sum(ETA), 200)
    assert s == F(1, 2)
    # Subtract all disclosed blocks. Simultaneously diagonalize the
    # remaining D/B exchange on both routes and check each determinant.
    x = F(4, 8) - s * F(4, 5)
    y = F(3, 8) - s * F(3, 5)
    norms = [x * x + (y - sign * F(1, 8)) ** 2 for sign in (-1, 1)]
    norms.append(x * x + y * y)
    assert norms == [F(1, 20), F(1, 80), F(1, 64)]
    assert max(norms) < wait
    assert used + 6 == 48 <= 8 * 8
