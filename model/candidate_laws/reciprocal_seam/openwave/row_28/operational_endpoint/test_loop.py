"""Independent controls for the local loop response."""

from fractions import Fraction as Q
from itertools import combinations
import json

import pytest
from . import read as m


def triangle(w):
    cols = [{} for _ in range(3)]
    for i, j in combinations(range(3), 2):
        cols[i][i + j] = 1
        cols[j][i + j] = -1
    a = [Q(1), Q(2), w]
    p = m.polynomial(cols, a, 4)
    return cols, a, p


def test_absolute():
    for w in (Q(1), Q(1, 3), Q(9), Q(10**40)):
        c, a, p = triangle(w)
        x = [r[0] for r in m.readbacks(c, a, {0: 1}, [0], 4)]
        assert m.check(x, p) == 1 - Q(1, 3 + w)
        assert m.bound(x[:2]) <= m.check(x, p)
        x[4] += Q(1, 10**9)
        with pytest.raises(AssertionError):
            m.check(x, p)


def test_difference_has_no_area_signal():
    for w in (Q(2), Q(5)):
        c, a, p = triangle(w)
        pair = m.readbacks(c, a, {0: 2, 1: -1}, [0, 1], 4)
        assert m.check([2 * x - y for x, y in pair], p) == 6


def test_two_faces_same_first_return():
    c, a, p = triangle(Q(3))
    # Variation on a remote triangle vertex can change the total.
    c2, a2, p2 = triangle(Q(4))
    a2[1] = Q(12, 7)
    p2 = m.polynomial(c2, a2, 4)
    x = [r[0] for r in m.readbacks(c, a, {0: 1}, [0], 4)]
    y = [r[0] for r in m.readbacks(c2, a2, {0: 1}, [0], 4)]
    assert x[:2] == y[:2] and m.check(x, p) != m.check(y, p2)


def test_prefix():
    rec = m.local()
    assert rec == json.loads((m.HERE / "record.json").read_text())["level202"]
    assert Q(rec["records"][1]["area_floor"]) > 91
    assert rec["records"][2]["area_floor"] == "0"
