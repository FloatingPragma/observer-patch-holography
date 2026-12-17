"""Audit the two exterior panels and direct linear independence over the rationals."""

import json
from fractions import Fraction as F

import sympy as sy

from . import rail_caps as rc


def test_replay():
    d = rc.read("rail_caps")
    assert json.loads(json.dumps(rc.make())) == d
    assert d["entries"] == 1372 and d["held_receiver_entries"] == 980


def test_full_order():
    d = rc.read("rail_caps")
    lags = [rc.decode(m) for m in d["responses"]]
    J = rc.ordered(lags, range(14))
    assert J.T == -J and J.to_DM().rank() == 72
    assert d["determinant_residue"] == 720184
    for i in range(1, 8):
        assert lags[i] == lags[i].T
    assert lags[1].rank() == 9
    for name in ("left", "right"):
        assert len(d["exterior"][name]) == 9
        assert all(len(p) == 54 for p in d["exterior"][name])


def test_closure_alphabet():
    z = rc.read("rail_caps")["closure_comparison"]
    assert len(z["backgrounds"]) == 9
    rows = sy.Matrix(
        [[F(x) for x in e["Q1_BK1_R2_relative_to_AD"]] for e in z["observations"]]
    )
    assert rows[:, 0] == sy.Matrix([0, 2, -2, 0]) / 9
    assert rows[:, 1] == sy.Matrix([0, -4, -4, -8]) / 9
    assert rows[:, 1] == 18 * rows[:, 2]
    assert len({tuple(row[:2]) for row in rows.tolist()}) == 4
