from fractions import Fraction as Q
from pathlib import Path
import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution import read

SAVED = json.loads(Path(__file__).with_name("record.json").read_bytes())


def test_receipt():
    assert json.loads(json.dumps(read.measure())) == SAVED


def test_three_loops_recover_four_areas():
    h = sp.Matrix(SAVED["response"]).inv()
    assert read.recover(h) == [Q(5, 6), Q(1), Q(7), Q(907, 6)]
    h[0, 2] = h[2, 0] = 0
    with pytest.raises(AssertionError):
        read.recover(h)


def test_dual_and_mixed_cost():
    h = sp.Matrix(SAVED["inverse"])
    a = sp.Matrix([sp.Rational(v) for v in SAVED["inferred"][:-1]])
    t = sp.Matrix([1, -2, 1])
    assert (a.T * h * t)[0] == 0
    assert (t.T * h * t)[0] == sum(t[i] ** 2 / a[i] for i in range(3))
    v = sum(a)
    assert (a.T * h * a)[0] / v**2 == 1 / v + 1 / (160 - v)
    assert (
        Q(SAVED["minimum"])
        == Q(SAVED["checks"][0]["energy"])
        < Q(SAVED["checks"][1]["energy"])
    )


def test_equal_area_different_next_reading():
    t = SAVED["control"]
    assert set(t["faces"][0]).isdisjoint(t["faces"][1])
    assert t["unequal"] > 0 and t["matched"] >= t["unequal"]
    assert t["second"][0][0] != t["second"][1][0]


def test_closure():
    bank = SAVED["launches"]
    g, h = (sp.Matrix([r["first_two"][t] for r in bank]) for t in (0, 1))
    d = 9 * (g - h) - g * sp.Matrix(SAVED["inverse"]) * g
    assert d.is_positive_definite
    assert [str(d[:i, :i].det()) for i in (1, 2, 3)] == SAVED["excess_minors"]
    assert SAVED["home_seam_ranks"] == {"0": 26, "1": 107, "2": 184}
