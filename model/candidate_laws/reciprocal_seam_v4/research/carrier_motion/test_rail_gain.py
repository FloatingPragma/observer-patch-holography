"""Independent mixed comparison and control for the conserved generator test."""

import json
from fractions import Fraction as F
from itertools import product
from math import pi, sin, sqrt

import pytest
import sympy as sy

from . import rail_gain as rg


def test_two_readings_and_noise():
    data = rg.read("rail_gain")
    assert json.loads(json.dumps(rg.make())) == data
    bounds = data["pulse_bounds"]
    assert F(bounds["1"]["B"]) == 9
    assert F(bounds["2"]["B"]) == F(181, 18)
    assert F(bounds["7"]["B"]) == F(43618595053717, 4255779528000)
    assert F(bounds["1"]["minimum_gap_at_resolution"]) < 0
    assert F(bounds["7"]["minimum_gap_at_resolution"]) > F(153, 10000)
    for tag, d in [("base", 0), ("gain", 1 / 9), ("outside", 0), ("shape", 0)]:
        g = pi / 4
        w = sqrt(g * g + d * d)
        prob = (g * sin(w) / w) ** 2
        odd = 0.5 - prob * d / g
        lo, hi = map(F, data["detuning_bounds"][tag])
        for a, b in product((-1e-5, 1e-5), repeat=2):
            assert float(lo) < g * (0.5 - odd + a) / (prob + b) < float(hi)
    with pytest.raises(AssertionError):
        rg.box({"hop": 0, "odd": 0.5, "change": 4})


def test_cost_on_two_coupled_copies():
    # Same rotations on both planes, arbitrary positive cross-term between copies.
    M = sy.diag(
        *(
            [
                sy.Matrix(
                    [
                        [sy.Rational(3, 5), -sy.Rational(4, 5)],
                        [sy.Rational(4, 5), sy.Rational(3, 5)],
                    ]
                )
            ]
            * 2
        )
    )
    W = sy.kronecker_product(sy.Matrix([[3, 1], [1, 2]]), sy.eye(2))
    assert M.T * W * M == W
    a, u = sy.Matrix([1, 3, -1, 2]), sy.Matrix([2, -2, 0, -1])
    L = 18 * (2 * u - M * u - M.T * u)
    b = 54 * (M.T * u - u)

    def q(v):
        return v.dot(W * v) + v[0] - 3 * v[3] + 5

    d = (q(a + L + 4 * u) - q(a + L) - q(a + 4 * u) + q(a)) / 2
    assert 81 * d == q(a + b) + q(a - b) - 2 * q(a)
    assert d != 0 and 81 * d != q(a + 2 * b) + q(a - 2 * b) - 2 * q(a)
