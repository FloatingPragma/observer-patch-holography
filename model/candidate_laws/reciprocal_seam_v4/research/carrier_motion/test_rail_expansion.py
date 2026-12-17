"""Independent endpoint and sign checks on the possible echo appointments."""

import json
from fractions import Fraction as F
from itertools import combinations
from math import exp, pi

from . import rail_expansion as r


def test_all_clock_corners():
    data = json.loads((r.HERE / "rail_clock.json").read_bytes())
    for panel in data["panels"].values():
        X = [(exp(-2 * pi * hi), exp(-2 * pi * lo)) for lo, hi in panel["times"]]
        margins = []
        for (a, b), (c, d) in r.ORDERED:
            lo1, hi1 = X[a][0] - X[b][1], X[a][1] - X[b][0]
            lo2, hi2 = X[c][0] - X[d][1], X[c][1] - X[d][0]
            margins.append(max(lo1 / hi2, lo2 / hi1))
        assert len(margins) == 825 and min(margins) > 1.01709
        assert r.ORDERED[margins.index(min(margins))] == ((6, 7), (7, 10))
        assert X[2][1] < 1 - X[1][1]
        assert X[4][1] < 2 * X[1][0] - 1 < 2 * X[1][1] - 1 < X[3][0]


def test_fractional_map_and_near_limit():
    for c in (F(0), F(1, 8), F(1), F(8)):
        for x in (F(1, 4), F(2, 3)):
            for j in (F(1, 3), F(9, 10), F(999999, 10**6)):
                d = j * x / (1 + c * x)

                def inverse(u, c=c):
                    return u / (1 - c * u)

                u = inverse(1 / (1 + c) - d)
                v = inverse(x / (1 + c * x) - d)
                ratio = (1 - u) / (x - v)
                bound = (1 + c) ** 2 / (1 + x * ((1 + c) ** 2 - 1))
                assert ratio >= bound and (ratio == 1) == (c == 0)
                if j > F(99, 100):
                    assert ratio - bound < F(1, 10000)
                assert (1 - ratio * x) * ((1 + c) ** 2 - 1) <= ratio - 1


def test_direct_search_at_every_two_echo_fit():
    # Compare every geometric difference at each independently bisected rate.
    # Grouping repeats finds the maximal schedules without polynomial gcds.
    total = set()
    for (a, b), (c, d) in r.ORDERED:
        if d - c <= b - a:
            continue
        lo, hi = 0.0, 1.0
        for _ in range(60):
            z = (lo + hi) / 2
            if z**a - z**b > z**c - z**d:
                lo = z
            else:
                hi = z
        target = z**a - z**b
        hit = [(i, j) for i, j in r.PAIRS if abs(z**i - z**j - target) < 1e-11]
        for size in range(2, len(hit) + 1):
            total.update(combinations(hit, size))
    assert [sum(len(p) == n for p in total) for n in (2, 3, 4, 5)] == [330, 15, 2, 0]


def test_lag_cancellation():
    z = 0.75
    launch = [1, z, z**2]

    def det(q):
        x, y, w = launch
        a, b, c = q
        return (a - b) * (y - w) - (b - c) * (x - y)

    assert abs(det([0.8 * x - 0.2 for x in launch])) < 1e-13
    assert det([(0.8 * x - 0.2) / (1 + 0.2 * x) for x in launch]) < 0


def test_receipt():
    assert r.make() == json.loads((r.HERE / "rail_expansion.json").read_bytes())
