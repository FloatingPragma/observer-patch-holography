"""Count-matched words with conflicting duration requirements at the same receiver."""

import json
from collections import Counter
from fractions import Fraction
from math import log, pi, sqrt

from . import route_price as r

EDGES = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7))


def replay(word, letter):
    """Exact integer turns, omitting common electric phase and sqrt(2) normalization."""
    x, y = [0] * 8, [0] * 8
    x[2 * letter] = 1
    x[2 * letter + 1] = 1 if letter == 2 else -1
    scale = 1
    price = Fraction()
    for edge in (*word, 0, 2, 4, 6):
        i, j = EDGES[edge]
        dx, dy = x[i] - x[j], y[i] - y[j]
        price += Fraction(dx**2 + dy**2, 2 * scale**2)
        x, y = [2 * a for a in x], [2 * a for a in y]
        x[i] -= dx - dy
        x[j] += dx - dy
        y[i] -= dx + dy
        y[j] += dx + dy
        scale *= 2
    return tuple(Fraction(a, scale) for a in x + y), price


def test_identical_delivery_and_changed_price():
    for route in r.INSERT:
        base = r.src.radii.BALANCED[route]
        first, second = (r.schedule(route, role) for role in r.ROLES)
        assert len(base) == 54 and len(first) == 82
        assert Counter(first) == Counter(second)
        prices = []
        for word in (base, first, second):
            output, cost = zip(*(replay(word, j) for j in range(3)), strict=True)
            if not prices:
                reference = output
            assert output == reference
            assert cost[0] == cost[1]
            prices.append((cost[0] - cost[2]) / 2)
        assert prices == [7, 1, 0]  # Units of the two exposure contrast.
        assert 0.742 < prices[0] / (3 * pi) < 0.743
        assert 0.106 < prices[1] / (3 * pi) < 0.107


def test_clock_ratio_from_stopped_counts():
    doc = json.loads(r.OUT.read_bytes())
    n = doc["copies"]
    radius = sqrt(2 * 86 * log(72 / 1e-8) / n) + 1e-8
    assert n == 2**22 and radius < 0.03051
    for name in ("centre", "plus"):
        bands = []
        for role in ("travel", "inclusive"):
            rows = doc["experiments"][name][role]["readings"]
            assert len(rows) == 86 and all(sum(b) == n for _, _, d in rows for b in d)
            active = sum(d[0][2] + d[1][2] - 2 * d[2][2] for _, _, d in rows) / n
            bands.append(
                ((active - 2 * radius) / (6 * pi), (active + 2 * radius) / (6 * pi))
            )
        (lo, hi), (a, b) = bands
        assert 0.1027 < lo < hi < 0.1096
        assert a < 0 < b < 0.00318
        assert lo > 32 * b
