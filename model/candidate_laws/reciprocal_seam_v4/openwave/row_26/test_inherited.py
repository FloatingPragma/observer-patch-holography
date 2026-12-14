"""Independent current sums, the unsorted launch law and the one-link control."""

from collections import Counter
from fractions import Fraction as Q
import json
from math import hypot, pi, sin

import pytest

from . import inherited as m


def test_inward_and_payer():
    d = m.run()
    assert d == json.loads(m.OUT.read_bytes())
    assert d["payments"] == [["0", "722"]] * 3 and d["local_control"] == ["722", "0"]
    p = m.receipt(m.PUMP, m.PIN[0])
    for t in p["paths"]:
        assert [row["t"] for row in t["history"]] == [0, 1, 2, 3]
        assert [Q(row["inward"]) for row in t["current"]] == [0, 722, 0]
    with pytest.raises(ValueError):
        m.receipt(m.PUMP, m.PIN[2])


def test_same_current_reversed_projections():
    d = m.run()
    a, b = d["codes"]
    assert sorted(a) == sorted(b) == ["1360241312", "1360241374"]
    assert 3.71e-10 < d["reply_interval"][0] < d["reply_interval"][1] < 3.74e-10
    for station in a:
        for i in (0, 1):
            assert Q(a[station][i]) * Q(b[station][i]) < 0
        assert Q(a[station][2]) == Q(b[station][2]) == Q(2, 171**2)
    laws = []
    for code in m.receipt(m.CONTACT / "paired", m.PIN[2])["codes"]:
        words = code["positive"]
        assert sorted(map(sum, words)) == [-4, 4, 4, 4]
        laws.append(Counter((s * x, s * y) for x, y in words for s in (-1, 1)))
    assert laws[0] == laws[1]


def test_released_pair_is_distinguishable():
    pair = m.run()["separate_pair"]
    assert pair["owners"] == [1360241362, 1360241374]
    t = m.swap_term(1, 4, 0)
    assert (t.left, t.right, t.amplitude, pair["booked_flux"]) == (4, 1, 1, -1)
    g = pi / 4
    w = hypot(g, 1 / 216)
    p = pair["probability_after_one_release_count"]
    assert abs(p - (g * sin(w) / w) ** 2) < 1e-12 and p < 0.5
