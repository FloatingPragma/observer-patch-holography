"""Independent time evolution, powered areas, and reach of the two detector tests."""

from fractions import Fraction as Q
import json
from math import sqrt

import pytest
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
import sympy as s

from . import read


def test_replay():
    r = read.record()
    assert r == json.loads((read.HERE / "record.json").read_text())
    a = r["neutral"]
    for protocol in ("held", "released"):
        assert a["derivatives"][protocol] == {
            "0": ["0", "0"],
            "2": ["0", "0"],
            "4": ["0", "581/8"],
        }
    assert len(a["samples"]) == 4
    for v in a["samples"]:
        low, high = v["z_times_1e10"]
        if v["name"] == "reference":
            assert low <= 10**10 <= high
        elif v["role"] == "held_outer":
            assert 9997891832 <= low < high <= 9997891835
        else:
            assert 9925898175 <= low < high <= 9925898178
    assert (
        max(map(Q, r["centred_returns"]["ratios"]))
        < Q(18, 5)
        < 192 / (5 * Q(22, 7) ** 2)
    )


def test_free_clock():
    y, v, k, m, p = s.symbols("y v k m p", positive=True)

    def der(f):
        return v * f.diff(y) + (k * y - m / y**2) * f.diff(v)

    z = y**p
    acc = der(der(z))
    snap = der(der(acc))
    ratio = s.cancel((snap / acc).subs({y: 1, v: 0}))
    assert s.expand(ratio - ((3 * p - 2) * k + (5 - 3 * p) * m)) == 0
    assert s.solve(ratio.diff(m), p) == [s.Rational(5, 3)]
    u = z.subs(p, s.Rational(5, 3))
    assert (
        s.simplify(der(der(der(u))) / der(u) - 3 * k + s.Rational(2, 9) * (v / y) ** 2)
        == 0
    )


def test_centroid_and_clock():
    t, a, b, c, e, f = s.symbols("t a b c e f", real=True)
    # t is proper time. Use arbitrary analytic action and station sum through order 4.
    act = a * t + b * t * t + c * t**3
    diff = s.Rational(581, 8) * act**4 / 24
    total = 1 + e * act**2 + f * act**4
    radius = 1 - diff / (5 * total)
    z = radius ** s.Rational(5, 3)
    assert s.diff(z, t, 2).subs(t, 0) == 0
    assert s.diff(z, t, 4).subs(t, 0) == -s.Rational(581, 24) * a**4
    # A cubic clock defect *can* mimic curvature when the second derivative is nonzero.
    u = t + c * t**3 / 6
    signal = u**2 / 2 + f * u**4 / 24
    assert s.diff(signal, t, 4).subs(t, 0) == f + 4 * c


def flight(w, sgn, theta):
    def integrand(u):
        x = u * u
        return sqrt(2 * (1 + sgn * x) / (1 + theta * x * (3 + sgn * x) / 2))

    return quad(integrand, 0, sqrt(w), epsabs=1e-13, epsrel=1e-13)[0]


@pytest.mark.parametrize("k,m", [(1 / 16, 3 / 16), (1 / 16, 0), (0, 1 / 8)])
def test_two_times(k, m):
    h = 0.65
    sol = solve_ivp(
        lambda _, y: [y[1], k * y[0] - m / y[0] ** 2],
        [0, 3 * h],
        [1, 0],
        t_eval=[h, 2 * h, 3 * h],
        method="DOP853",
        atol=1e-14,
        rtol=1e-13,
    )
    a, b, c = sol.y[0]
    sign = 1 if a > 1 else -1

    def t(y, theta):
        return flight(abs(y - 1), sign, theta)

    def residual(theta):
        return t(b, theta) / t(a, theta) - 2

    assert residual(0) > residual(1) > residual(10)
    theta = 0 if abs(residual(0)) < 1e-10 else brentq(residual, 0, 10)
    unit = t(a, theta) / h
    assert abs(theta * unit**2 - k) < 1e-10
    assert abs(t(c, theta) / unit - 3 * h) < 1e-10
    assert (b ** (5 / 3) - 1) / (a ** (5 / 3) - 1) > 192 / (5 * (22 / 7) ** 2)
    # A clock gain of two reconstructs one quarter of the original curvature.
    assert abs(theta * (t(a, theta) / (2 * h)) ** 2 - k / 4) < 1e-10
