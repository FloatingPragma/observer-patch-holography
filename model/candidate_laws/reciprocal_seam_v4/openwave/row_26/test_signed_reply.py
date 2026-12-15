"""All-input identity and signed held comparison with a false positive control."""

from fractions import Fraction as F
import json

import sympy as sp

from . import signed_reply as r


def test_arbitrary_three_colours():
    eye = sp.eye(27)
    x, y, z = [sp.Matrix(s.astype(int)) for s in (r.f.DG, r.f.GH, r.f.DH)]
    first, next_odd, other = [(eye - s) / 2 for s in (x, y, z)]
    slope = sp.I * (next_odd * first - first * next_odd)
    turn = (eye + sp.I * y) / (1 + sp.I)
    live = (turn.H * first * turn).expand()
    assert live == (first + other) / 2 + slope

    # Pull back H's two-name match through the two fresh final turns.
    def match(odd):
        return eye / 3 + ((eye - odd) / 2 - eye / 3) / 4

    reset = (first + eye / 3) / 2
    assert -8 * (match(live) - match(reset)) - (other - eye / 3) / 2 == slope


def test_held_controls():
    data = r.report()
    assert json.loads(r.OUT.read_bytes()) == json.loads(json.dumps(data, default=str))
    ordinary, second, low, high, control = data["readings"]
    for row in data["readings"]:
        assert row["product"] == row["predicted"] == -row["chi"] / 3
    assert ordinary["live"] == low["live"] == F(65, 192)
    assert second["live"] == high["live"] == F(63, 192)
    assert ordinary["chi"] == second["chi"] == 0
    assert low["chi"] == -high["chi"] == -F(1, 24)
    assert control["hi_odd"] == F(5, 18)
    assert -8 * (control["live"] - control["reset"]) == -F(1, 36)
    assert control["chi"] == 0
