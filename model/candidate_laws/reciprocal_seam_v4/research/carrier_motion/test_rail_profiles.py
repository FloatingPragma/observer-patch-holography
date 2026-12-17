"""Reconstruct with centred averages, including an independent disturbance and a precision test."""

import json
from fractions import Fraction as F
from itertools import product

import pytest
import sympy as sy

from . import rail_profiles as rp


def test_replay():
    r = rp.read("rail_profiles")
    assert json.loads(json.dumps(rp.make())) == r
    assert r["checked_entries"] == 432 and r["faces_for_check"] == 170
    lo, hi = map(F, r["angular_control"]["minimum_operator_error_interval"])
    assert 0.058398876 < lo < hi < 0.058398877
    assert 1.71e8 < float(F(r["layer_row_sums"][-1])) < 1.72e8


def test_contrasts():
    for a, b, c in product(range(-4, 5, 2), repeat=3):
        q, k, g = F(-a - b, 18), F(-a + b, 9), F(-22 * a - 2 * b - c, 162)
        for u, v, w in product([F(1, 325), F(-1, 325)], repeat=3):
            assert rp.identified(q + u, k + v, g + w) == (a, b, c)
    assert rp.identified(F(), F(), F(-1, 323)) == (0, 0, 1)


def test_peeling_by_averaging():
    d = rp.read("rail_profiles")
    R, W, Z = rp.basis(rp.read("rail_caps"))
    y = {int(t): rp.decode(m) for t, m in d["increments"].items()}
    with pytest.raises(ValueError, match="missing"):
        rp.recover(y, 3, R, W)
    for t in (4, 5, 6):
        u = y
        out = []
        for _ in range(4):
            out.append(u[t])
            u = {k: (u[k - 1] + u[k + 1]) / 2 for k in range(min(u) + 1, max(u))}
        target = rp.decode(d["profiles"][str(t)])
        assert R.T * sy.Matrix.vstack(*out) == W * target
    drive = rp.decode(d["terminal_drive"])
    assert all(any(x != 0 for x in drive[:, j]) for j in range(4))
    assert Z.shape == (36, 36)
