"""An interior projectivity, orientation tests and the exact curvature identity."""

import json
from math import pi
import numpy as np
import sympy as sp

from . import read as turn


def test_replay():
    expected = json.loads((turn.HERE / "record.json").read_bytes())
    actual = turn.read()
    for a, b in zip(actual["runs"], expected["runs"], strict=True):
        for x, y in zip(a.pop("comparisons"), b.pop("comparisons"), strict=True):
            assert x.keys() == y.keys()
            for k, v in x.items():
                np.testing.assert_allclose(v, y[k], rtol=1e-12, atol=2e-13)
    assert actual == expected


def test_control():
    half = turn.triangle(1, pi / 2)
    assert abs(half["partner_x_at_home_y"] + 9 / 41) < 1e-12
    assert abs(half["partner_x_at_home_x"] - 40 / 41) < 1e-12
    near = turn.near
    g = turn.HOME
    # Identical balanced returns with opposite orientation of a partner axis.
    k = turn.leg(g, (turn.UNIT + 3 * turn.X / 5) / 2)
    v = turn.leg(k, (turn.UNIT + 3 * turn.Y / 5) / 2)
    end = turn.leg(v, turn.UNIT / 2)
    extra = end @ turn.Z
    near(turn.ball.marginal(end), turn.ball.marginal(extra))
    near(turn.joint(extra)[1, 0], 9 / 41)
    near(turn.joint(extra)[0, 0], -40 / 41)


def test_two_projections_with_all_sites_interior():
    # The general formula works for ALL -1 < z < 1, independently of 0 < x < 1.
    u, v = sp.symbols("u v", positive=True)
    x = u / (1 + u)
    z = (v - 1) / (v + 1)
    next_z = (z + x) / (1 + z * x)
    p = turn.pulse.marks(x)
    first, second = [sp.Matrix(p[label]) for label in ("I", "K")]
    w = sp.Matrix([3 * z / (4 - z), (1 - z) / (2 * (4 - z))])

    def positive(val):
        for expr in sp.factor(val).as_numer_denom():
            assert all(q > 0 for q in sp.Poly(sp.expand(expr), u, v).coeffs())

    for centre, axis in [(first, z), (second, next_z)]:
        f = sp.cancel(w[1] / centre[1])
        positive(f)
        positive(1 - f)
        positive(1 - centre.dot(centre))
        assert sp.cancel(w[0] - f * centre[0] - (1 - f) * axis) == 0
    positive(1 - w.dot(w))
    positive(next_z - z)
    positive(1 - next_z**2)
    assert sp.cancel(w[0] + 8 * w[1] - 1) == 0
    for centre in [first, second]:
        positive(centre[0] + 8 * centre[1] - 1)


def test_exact_rotation_and_projectivity():
    a, b = sp.symbols("a b", real=True)
    sig_x = sp.Matrix([[0, 1], [1, 0]])
    sig_y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    unit = sp.eye(2)
    raw = (unit - a * sig_x) * (unit + b * sig_y)
    d = sp.diag(1 + sp.I * a * b, 1 - sp.I * a * b)
    positive = sp.expand(raw * d)
    assert positive == positive.adjoint()
    assert positive.trace() == 2 * (1 + a * a * b * b)
    assert sp.factor(positive.det()) == (a - 1) * (a + 1) * (b - 1) * (b + 1) * (
        1 + a * a * b * b
    )
    assert (
        sp.expand(d * sig_x * d.adjoint())
        == (1 - a * a * b * b) * sig_x - 2 * a * b * sig_y
    )
    t, J = sp.symbols("t J", positive=True)
    x, y, z = [
        s + J / s for s in [t, (t * t + 1) / (2 * t), t * (t * t + 3) / (3 * t * t + 1)]
    ]
    assert (
        sp.factor(
            z * (x + y)
            - x * (3 * y - x)
            - 4 * J * (J - 1) * (t * t - 1) ** 2 / (t * t * (t * t + 1) * (t * t + 3))
        )
        == 0
    )
    assert sp.factor((x * (2 * y - x)).subs(J, 1)) == 4


def test_four_points_can_fit_an_interior_rescaling():
    # K=1, transverse half radius 1/2 instead of 1/3, and A=3/2.
    # Two inverse pairs define a projectivity, but the fifth conflicts.
    def inverse(t):
        g = sp.Rational(3, 2) * t
        return (g + 1 / g) / 2

    p, b, c = map(inverse, [3, sp.Rational(5, 3), sp.Rational(9, 7)])
    q = p * (2 * b - p)

    def shift(z):
        return (p * z + q) / (z + p)

    assert p > b > c > 1
    assert shift(-b) == -p and shift(p) == b
    assert q > 1 and shift(b) != c


def test_paired_echo():
    from . import echo

    assert echo.read() == json.loads((turn.HERE / "echo.json").read_bytes())


def test_two_successive_triangles():
    from . import twice

    assert twice.read() == json.loads((turn.HERE / "twice.json").read_bytes())
    # An affine offset and a denominator tilt cannot hide on both triangles.
    for b, c in [(0.01, 0), (0, 0.1), (0.01, -0.1), (0.03, -0.25), (0, 0)]:
        fits = []
        for band in twice.BANDS:
            args = [float(twice.WEIGHTS[i]) for i in band]
            projected = [(x + b) / (1 + c * x) for x in args]
            fits.append(
                abs(twice.angle_ratios(*args) - twice.angle_ratios(*projected)) < 1e-12
            )
        assert all(fits) == (b == c == 0)
