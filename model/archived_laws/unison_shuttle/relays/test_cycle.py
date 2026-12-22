"""Compare the integer certificates against exhaustive small graphs."""

from fractions import Fraction
from itertools import permutations
import json

import numpy as np
import pytest

from .cycle import check, solve


def brute(n, edges):
    values = []
    for k in range(2, n + 1):
        for path in permutations(range(n), k):
            if path[0] != min(path):
                continue
            try:
                score = sum(edges[a, b] for a, b in zip(path, path[1:] + path[:1]))
            except KeyError:
                continue
            values.append(Fraction(score, k))
    return max(values, default=None)


def case(n, edges):
    i, j = zip(*sorted(edges))
    w = [edges[a, b] for a, b in zip(i, j, strict=True)]
    args = (
        n,
        np.asarray(i, dtype=np.int16),
        np.asarray(j, dtype=np.uint16),
        np.asarray(w, dtype=np.int32),
    )
    expected = brute(n, edges)
    if expected is None:
        with pytest.raises(ValueError, match="no directed cycle"):
            solve(*args)
        return
    cert = json.loads(json.dumps(solve(*args)))
    assert check(*args, cert)
    assert Fraction(cert["total"], len(cert["cycle"])) == expected
    cycle = cert["cycle"]
    assert sum(w[k] for k in cycle) == cert["total"]
    assert [j[k] for k in cycle] == [i[k] for k in cycle[1:] + cycle[:1]]
    p = cert["potential"]
    for a, b in edges:
        assert len(cycle) * edges[a, b] <= cert["total"] + p[b] - p[a]


def test_small():
    case(6, {(0, 1): 3200000, (1, 2): 3200000, (3, 4): 0, (4, 3): 0})
    case(5, {(0, 1): 6, (1, 2): 1, (2, 3): 1, (3, 0): 2, (3, 4): 3200000})
    case(4, {(0, 1): 1, (1, 2): 0, (2, 3): 2})
    rng = np.random.default_rng(187)
    for n in range(2, 8):
        for _ in range(5):
            edges = {
                (i, j): int(rng.integers(3200001))
                for i in range(n)
                for j in range(n)
                if i != j and rng.random() < 0.45
            }
            edges[0, 1] = 3200000
            case(n, edges)


def test_close_means_and_maximum_size():
    # Disjoint cycles of length 959 and 961. A one-unit deficit on each.
    n = 1920
    i = np.arange(n)
    j = i + 1
    j[958], j[-1] = 0, 959
    w = np.full(n, 3200000)
    w[0] -= 1
    w[-1] -= 1
    cert = solve(n, i, j, w)
    assert set(cert["cycle"]) == set(range(959, n))
    assert cert["total"] == 3200000 * 961 - 1
    assert check(n, i, j, w, cert)


def test_tamper():
    args = (4, [0, 1, 2, 3], [1, 0, 3, 2], [9, 0, 1, 1])
    cert = solve(*args)
    assert check(*args, {**cert, "potential": [x + 2**80 for x in cert["potential"]]})
    for edit in (
        dict(total=10),
        dict(total=9.0),
        dict(cycle=[0, 3]),
        dict(cycle=[0, 1, 0, 1], total=18),
        dict(cycle=[2, 3], total=2),
        dict(cycle=[0, -1]),
        dict(potential=[0] * 4),
        dict(potential=[True] * 4),
        dict(potential=[]),
    ):
        with pytest.raises(ValueError):
            check(*args, {**cert, **edit})
    for bad in ([0, -1, 0, 0], [0, 0, 0, 3200001], [0.0, 1.0, 2.0, 3.0]):
        with pytest.raises(ValueError):
            solve(*args[:3], bad)
