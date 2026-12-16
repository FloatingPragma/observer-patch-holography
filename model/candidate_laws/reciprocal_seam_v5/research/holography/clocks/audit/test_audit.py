"""Small independent checks on the seven clocks and four-coordinate placements."""

import json
from fractions import Fraction
from itertools import combinations, pairwise

from . import audit


def results():
    return json.loads((audit.HERE / "results.json").read_bytes())


def test_reciprocity_identity():
    d = audit.panel()
    assert all(d[i][j] == d[j][i] for i, j in combinations(range(7), 2))
    clock = audit.clock_test(d)
    assert clock["calibrated"]["held"]["0 to 4"] == ["3728", "3728"]
    assert len(clock["calibrated"]["held"]) == 9
    assert json.loads(json.dumps(clock)) == results()["clocks"]


def test_triangle_lower_and_attained_rates():
    d = audit.panel()
    for tag in ("2", "3", "g4", "g5"):
        pts = audit.anchors(int(tag) if tag.isdigit() else tag)
        entries = results()[tag]["tetrahedral"]
        assert len({tuple(e["signs"]) for e in entries}) == 8
        for e in entries:
            t = [
                Fraction(sum(x * s for x, s in zip(v, e["signs"], strict=True)), 4)
                for v in pts
            ]
            eps = Fraction(e["sharp_error"])
            s = list(map(Fraction, e["attained_rates"]))
            pair = list(pairwise(e["cycle"]))
            assert e["cycle"][0] == e["cycle"][-1]
            lower = abs(sum((t[i] - t[j]) / d[i][j] for i, j in pair))
            assert 2 * lower == eps * sum(Fraction(1, d[i][j]) for i, j in pair)
            flight = [
                [t[j] + s[j] * d[j][i] - t[i] for j in range(7)] for i in range(7)
            ]
            assert (
                max(
                    abs(flight[i][j] - flight[j][i])
                    for i, j in combinations(range(7), 2)
                )
                == eps
                > 0
            )


def test_signed_contrasts():
    key = 1597151115
    r = results()["g4"]["isolated"][str(key)]
    a, b = audit.anchors("g4"), audit.anchors("g5")
    assert r == [2, 3, 3, 1, 3726, 3725, 3727]
    assert audit.brute(a, r, True) == 0
    assert audit.brute(b, r, True) == 1
    y = tuple(k + 1 for k in a[3])
    assert [audit.dist(x, y) for x in a] == r
    assert len({tuple(v - c for v in q) for c, *q in b}) == 7
    for x4 in (-1, Fraction(-1, 2), 0):
        y = (*y[:3], x4)
        assert [audit.dist(x, y) for x in b] == r
        for j, x in enumerate(b):
            sign = 1 if j < 4 else -1
            assert max(sign * (f - g) for f, g in zip(y, x, strict=True)) == r[j]


def test_collision_control():
    a, b = audit.anchors(2), audit.anchors(3)
    for key, second, c in [(1597150344, 1597150346, 8), (1597150392, 1597150393, 9)]:
        d = results()["2"]["isolated"]
        r = d[str(key)]
        assert r == d[str(second)]
        assert audit.brute(a, r) == 0 and audit.brute(b, r) > 0
        point = (c, c - 2, c, c)
        assert [audit.dist(x, point) for x in a] == r
    near_b = results()["straight_axis_control"]
    assert audit.brute(audit.anchors(3, True), near_b) == -1
    assert audit.brute(b, near_b) >= 0
