"""Positive and negative geometric controls independent of the field update."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import sqrt

from . import read


def saved():
    return json.loads((read.HERE / "record.json").read_text())


def test_survey():
    a = saved()
    assert a["receiver_count"] == 369
    assert sum(a["pairs"].values()) == 369 * 368 // 2
    assert a["bookings"]["count"] == 3 * 369 - a["pairs"]["adjacent"]
    assert a["identified"] == a["with_contradiction"] == 21
    for t in a["cases"]:
        assert (
            len(set(t["group"] + [t["contradiction"]] + sum(t["selected_peers"], [])))
            == 21
        )
    b = a["survey"]
    assert b["total"] == 151634 and b["undecided"] == 0
    assert b["counts"] == dict(internal=68638, seventh=82956, additional_triple=40)
    assert [Q(i) for i in a["minimum"]] == [Q(1, 72), Q(1, 2592)]
    assert min(map(Q, a["minimum"])) - Q(1, 10000) > Q(2, 10000)


def infer(table):
    first = {i: {j for j, c in enumerate(r) if c == "1"} for i, r in enumerate(table)}
    second = {i: {j for j, c in enumerate(r) if c == "2"} for i, r in enumerate(table)}
    return first, second


def test_relay():
    table = saved()["example"]["timing"]
    group = (0, 1, 2, 3, 4, 5)
    first, second = infer(table)
    assert group in list(read.arrangements(first, second))
    assert (6, (0, 1, 4)) in list(read.fail(group, first, second))
    assert read.broad(first, second)["counts"] == dict(seventh=1)
    # Directions are normalized by their lengths, which preserves the dot signs.
    directions = [
        (1, 0, 0, 0),
        (0, 1, 0, 0),
        (0, 0, 1, 0),
        (0, 0, 0, 1),
        (1, 1, 0, 0),
        (0, 0, 1, 1),
        (0, 0, -2, -1),
    ]

    def code(i, j):
        if i == j:
            return "0"
        dot = sum(a * b for a, b in zip(directions[i], directions[j], strict=True))
        return "2" if dot == 0 else "1" if dot > 0 else "-"

    good = ["".join(code(i, j) for j in range(7)) for i in range(7)]
    assert [
        (i, j) for i, j in combinations(range(7), 2) if good[i][j] != table[i][j]
    ] == [(4, 6)]
    x, y = infer(good)
    assert not list(read.fail(group, x, y))
    assert read.broad(x, y)["undecided"] > 0


def test_rounding():
    coords = [(-67, 0), (67, 0), (-67, 120), (67, 120), (0, 0), (0, 120), (0, -90)]
    # A line lifted to a sphere of radius >= 10 has at most this squared stretch.
    stretch = Q(1000000, 1000000 - max(x * x + y * y for x, y in coords))
    table = saved()["example"]["timing"]
    for i, j in combinations(range(7), 2):
        d2 = Q(
            sum((x - y) ** 2 for x, y in zip(coords[i], coords[j], strict=True)), 10000
        )
        if table[i][j] == "-":
            assert d2 > 4
        else:
            n = int(table[i][j])
            assert (n - 1) ** 2 < d2 <= stretch * d2 < n * n


def test_tolerance():
    d = 0.001
    e = 2 * d + d * d
    a = e * (1 + e) / (1 - 3 * e)
    b = a * ((sqrt(2) + 1) / (sqrt(2) - 1)) ** 2
    assert b < 0.25
    assert b / (1 - 3 * b) < 0.08626
    assert 1 - (b / (1 - 3 * b)) ** 2 > 0.99256
