"""First-order identifiability, direct quadratures, and a density countercontrol."""

from fractions import Fraction as F
import json

import numpy as np
import sympy as sp

from . import ball_survey as s


def test_all_four_are_needed_for_the_unrestricted_linear_problem():
    # Columns are log area, volume, two clock factors, two density means.
    M = sp.Matrix(
        [[1, 0, 2, 0, 1, 0], [0, 1, 0, 1, 0, 1], [0, 0, 4, 0, 1, 0], [0, 0, 0, 4, 0, 1]]
    )
    w = sp.Matrix([[1, -sp.Rational(2, 3), -sp.Rational(1, 2), sp.Rational(1, 6)]])
    assert w * M == sp.Matrix(
        [[1, -sp.Rational(2, 3), 0, 0, sp.Rational(1, 2), -sp.Rational(1, 2)]]
    )
    # Fix density. For each deleted row prescribe a unit change in only that
    # reading, and verify that the true fixed-volume response changes.
    basis = sp.Matrix([[1, 1], [sp.Rational(3, 5), sp.Rational(3, 7)]])
    assert basis.det() != 0  # rim and volume means of r² and r⁴
    for i in range(4):
        hidden = M[:, :4].inv()[:, i]
        assert M[:, :4] * hidden == sp.eye(4)[:, i]
        assert hidden[0] - 2 * hidden[1] / 3 == w[i] != 0
    # Arbitrary common density drift cancels. A varying spatial bias does not.
    np.testing.assert_allclose(s.shape(1, 1, 1, 1), 0, atol=1e-15)


def test_finite_diamonds_and_degenerate_geometry():
    data = s.report()
    assert data == json.loads(s.OUT.read_text())
    assert data["primary"]["events"] == [456, 243531, 1038947815]
    b = data["primary"]["centre_factor"]
    assert b[0] > 3 * b[-1] > b[1] > b[-1]
    h = F(s.WIDTH)
    shell = F(3, 5) * ((1 + h) ** 5 - (1 - h) ** 5) / ((1 + h) ** 3 - (1 - h) ** 3)
    for row in data["synthetic"]["trials"]:
        span = F(row["span"])
        a, v = -4 * shell, -F(12, 5)
        extra = -4 * span**2 / 10
        np.testing.assert_allclose(
            row["log_slopes"],
            list(map(float, (a, v, a + extra, v + extra))),
            atol=1e-12,
            rtol=0,
        )
        expected = -F(4, 5) - 2 * (shell - 1) + 2 * span**2 / 15
        assert abs(row["shape_slope"] - float(expected)) < 1e-12
    # Ω=1-t φ, average φ on the boundary =1 and in the ball =3/5.
    # A flat metric with marker intensity Ω^4 gives the same observed counts.
    geometric = sp.Matrix([-2, -sp.Rational(9, 5), -1, -sp.Rational(3, 5)])
    a, v, r, q = geometric
    assert (a + 2 * r, v + q, 4 * r, 4 * q) == (
        -4,
        -sp.Rational(12, 5),
        -4,
        -sp.Rational(12, 5),
    )
    assert a - 2 * v / 3 == -sp.Rational(4, 5)
