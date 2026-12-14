from fractions import Fraction as F
import json
from math import ceil

import pytest
import sympy as sp

from . import dimension_volume as m


def test_same_thresholds_and_home():
    _, panel, _ = m.records()
    data = json.loads(m.OUT.read_bytes())
    assert json.loads(json.dumps(m.read())) == data
    for case in data["cases"]:
        points = case["positions_milli"]
        assert [[m.order.delay(p, q) for p in points] for q in points] == panel[
            "direct_records"
        ]
        x = data["extra_position_milli"]
        assert [m.order.delay(x, p) + data["extra_time"] for p in points] == panel[
            "extra_home"
        ]["arrivals"]
    # One tick exactly between suppliers adds an unwanted ancestor.
    with pytest.raises(AssertionError):
        m.verify(panel, 500)
    # Now the two suppliers exceed one unit from observer 0.
    with pytest.raises(AssertionError):
        m.verify(panel, 600)


def test_continuous_family_and_independent_volumes():
    _, panel, _ = m.records()
    for z in range(m.LOW, m.HIGH + 1):
        pts = m.placement(z)
        assert [
            m.order.delay(p, m.order.HOME) + m.order.EMISSION for p in pts
        ] == panel["extra_home"]["arrivals"]
        assert [[m.order.delay(p, q) for p in pts] for q in pts] == panel[
            "direct_records"
        ]
    vols = []
    for case in m.read()["cases"]:
        pts = [sp.Matrix(p) / 1000 for p in case["positions_milli"]]
        gram = sp.Matrix(3, 3, lambda i, j: pts[i + 2].dot(pts[j + 2]))
        volume = sp.sqrt(gram.det()) / 6
        assert volume == sp.Rational(case["volume"])
        vols.append(volume)
        distance = (pts[2] - pts[3]).norm()
        time = 2 * m.REPEATS * distance
        assert time == sp.Rational(case["return_ticks"])
        assert ceil(distance) * 2 * m.REPEATS == 24
        for err in [-F(19, 100), F(19, 100)]:
            assert bool(time + err <= 13) == case["by_tick_13"]
    assert vols[1] / vols[0] == sp.Rational(55, 51)
