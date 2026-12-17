"""A tilted closure with arbitrary velocity and a coupled metric/scalar test."""

import json
from math import exp

import numpy as np
import sympy as sy

from .. import cross
from . import check


def test_coupled_equations():
    # Check the scalar Euler equation after changing metric, including delta R.
    x, lap = sy.symbols("x lap")
    f = sy.exp(x / 2)
    u = 3 - 9 * x**2 + 8 * x**4
    assert sy.expand(u - 8 * (x * x - sy.Rational(9, 16)) ** 2) == sy.Rational(15, 32)
    kinetic = f - 3 * f.diff(x) ** 2 / (2 * f)
    assert sy.simplify(kinetic - 5 * f / 8) == 0
    scalar = f.diff(x) * (12 + 3 * (lap + 4) * x / 2) - 2 * (f**2 * u).diff(x)
    assert scalar.subs(x, 0) == 0
    assert (scalar.diff(x) + 2 * kinetic * lap).subs(x, 0).expand() == 2 * (lap + 18)
    # Independent graph-coordinate metric differentiation on ray and mixture.
    for w, v, u in cross.CASES:
        y, p, _, _ = cross.event(w, v, u)
        s, _, g = cross.graph(y)
        a = 1 / (3 * np.pi)
        psi = 4 * a / 7 * s * ((p @ y) ** 2 - (p @ cross.ETA @ p) / 7)
        _, einstein = cross.linearized(y, p, a)
        curvature = -np.trace(np.linalg.solve(g, einstein))
        assert abs(curvature + 21 * psi) < 1e-8
        # G_phys perturbation converted to Einstein metric is pure gauge.
        delta = cross.metric(y, p, a, 1) - g
        gauge = cross.gauge(y, p, a, offset=-a * (p @ cross.ETA @ p) / 49)
        np.testing.assert_allclose(delta + psi * g / 2, 2 * gauge, rtol=0, atol=2e-14)


def test_unknown_velocity_and_rest_gauge():
    # Differentiate arbitrary rest data along actual great circles. Prescribe
    # the time-time Hessian by the wave equation. Retain unrelated mixed jets.
    angle, lam = sy.symbols("angle lam")
    ab = sy.symbols("a:4")
    M = sy.Matrix([[3, -1, 2], [-1, 4, 3], [2, 3, -2]])
    W = [sy.Matrix(w) * sy.Rational(4, 7) for _, w in check.TILTS]
    assert W[1] + W[2] == W[3]
    assert W[1].cross(W[2]) != sy.zeros(3, 1)
    vel = sy.symbols("v:9")
    out = sy.zeros(4, 1)
    for i, weight in enumerate([-2, 1, 1]):
        z = sy.Matrix([7, 7, -7]) * sy.Rational((0, 1, -1)[i], 16)
        s = sy.sqrt(1 - z.dot(z))
        assert all(z.dot(w) == 0 for w in W)

        def initial(y, h):
            return h * y.dot(M * y) + sum(
                c * t for c, t in zip(ab, [*y, h], strict=True)
            )

        field = initial(z, s)
        # Trace on S^3 via Euclidean polynomial extension.
        lap = 2 * s * M.trace() - 15 * s * z.dot(M * z) - 3 * (field - s * z.dot(M * z))
        normal2 = lap - lam * field
        mix = sy.Matrix(vel[3 * i : 3 * i + 3])
        for j, w in enumerate(W):
            gamma = sy.sqrt(1 + w.dot(w))
            if j:
                unit = w / w.norm()
                sample = initial(
                    z * sy.cos(angle) + unit * sy.sin(angle), s * sy.cos(angle)
                )
                space = w.dot(w) * sample.diff(angle, 2).subs(angle, 0)
            else:
                space = 0
            total = gamma**2 * normal2 + 2 * gamma * mix.dot(w) + space
            out[j] += weight * (total + (lam + 3) * field) / (4 * s)
    assert sy.expand(out[0]) == -6 * z.dot(M * z) != 0
    a, b, c, d = out
    assert sy.simplify(b + c - d - a * check.multiplier(lam)) == 0
    assert sy.expand(b + c - d - a * check.multiplier(0)).subs(lam, -18) != 0
    assert sy.diff(b + c + d, vel[0]) != 0


def test_public_records():
    saved = json.loads((check.HERE / "result.json").read_text())
    assert saved == json.loads(json.dumps(check.run()))
    sharp = saved["ray"]
    control = saved["mixture"]
    assert 20 * exp(-check.TAIL) < 2e-12
    lo, hi = sharp["lambda_interval"]
    assert lo < -18 < hi < -16 and control["lambda_interval"] is None
    for key in ["rest", "held"]:
        x, d = sharp[key]
        assert abs(x + 6 * (49 / 80) ** 2) < d
        x, d = control[key]
        assert abs(x) < d
    for key in ["-18", "0", "2"]:
        x, d = sharp["residual_if_lambda"][key]
        assert (abs(x) < d) == (key == "-18")
        x, d = control["residual_if_lambda"][key]
        assert abs(x) < d


def test_unconstrained_rest_profile_can_spoof_all_four():
    # Orthonormal tangent coordinates with the third axis along the radial great circle.
    a, b, c, d = sy.symbols("a b c d")
    W = [sy.Matrix(w) * sy.Rational(4, 7) for _, w in check.TILTS]
    z = sy.Matrix([1, 1, -1])
    h = (
        a * W[1] * W[1].T
        + b * W[2] * W[2].T
        + c * (W[1] * W[2].T + W[2] * W[1].T)
        + d * z * z.T
    )
    obs = sy.Matrix([(1 + w.dot(w)) * h.trace() + w.dot(h * w) for w in W])
    assert obs.jacobian([a, b, c, d]).rank() == 4


def test_two_area_readers():
    # Integrate at a shifted coordinate radius and enforce fixed measured volume.
    from scipy.integrate import quad
    from scipy.optimize import brentq

    a = 1 / (3 * np.pi)
    for r in (0.32, 0.75):

        def psi(x):
            return 4 * a / 21 * np.cos(x) * np.sin(x) ** 2

        def volume(t, e):
            return quad(
                lambda x: 4 * np.pi * np.sin(x) ** 2 * (1 - 0.75 * e * psi(x)), 0, t
            )[0]

        def areas(e, r=r):
            radius = brentq(lambda t: volume(t, e) - volume(r, 0), r - 0.01, r + 0.01)
            return (
                4 * np.pi * np.sin(radius) ** 2 * np.array([1 - e * psi(radius) / 2, 1])
            )

        h = 1e-4
        ordinary, weighted = (areas(h) - areas(-h)) / (2 * h)
        target = -16 * np.pi * a / 105 * np.cos(r) * np.sin(r) ** 4
        np.testing.assert_allclose(
            [ordinary, weighted], [target, -1.5 * target], atol=1e-10
        )
