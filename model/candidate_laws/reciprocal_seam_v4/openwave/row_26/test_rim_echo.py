"""Differentiate the static metric, then compare echo means and controls."""

import json
import numpy as np
import sympy as sp
from scipy.integrate import quad

from . import rim_echo as e


def test_jet_from_metric():
    r, t = sp.symbols("r t", positive=True)
    m, n = sp.Function("m")(r), sp.Function("n")(r)
    h = 1 - r**2
    g = h - 2 * t * m / r
    lapse = sp.sqrt(h) * sp.exp(t * n)
    f = r / lapse

    # Optical differentiations and proper-time release use different factors.
    def radial(y):
        return sp.diff(y, r) * lapse * sp.sqrt(g)

    grad = radial(f)
    p = grad**2
    j = 4 * p**2 - 5 * p + 1 - 3 * p * f * radial(grad)

    def variation(x):
        return sp.factor(sp.diff(x, t).subs(t, 0))

    P = variation(p)
    J = variation(j)
    recovered = (
        h**3 * J / (3 * r)
        - h**2 * (6 + 7 * r * r) * P / (6 * r)
        + h**3 * sp.diff(P, r) / 2
    )
    assert sp.factor(recovered - m) == 0
    release = variation(r * r * g * sp.diff(lapse, r) / lapse)
    assert sp.factor(release + r * h * P / 2 + (2 - 1 / h) * m) == 0
    assert sp.factor(j.subs(t, 0) - r**4 / h**2) == 0
    assert sp.factor(P.subs({m: 1, n: -1 / (r * h)}).doit() - e.target(r)[0]) == 0
    assert sp.factor(J.subs({m: 1, n: -1 / (r * h)}).doit() - e.target(r)[1]) == 0


def test_integral_residual_and_amplification():
    # An independently varied m and D with both signs strict.
    def integral(fn):
        return quad(fn, e.U, e.V, epsabs=1e-12, epsrel=1e-12, limit=200)[0]

    def matter(r):
        return 1 + np.exp(r)

    def rest(r):
        return np.exp(r)

    def current(r):
        return np.cos(2 * r) ** 2

    def fall(r):
        return matter(r) - e.C * r * rest(r) + current(r)

    def raw(r):
        h = 1 - r**2
        p = -2 * (fall(r) + (2 - 1 / h) * matter(r)) / (r * h)
        slope = rest(r) - e.C * (1 + r) * rest(r) - 2 * np.sin(4 * r)
        dp = -2 * (slope + (2 - 1 / h) * rest(r) - 2 * r * matter(r) / h**2) / (
            r * h
        ) - p * (1 / r - 2 * r / h)
        return [
            p,
            (6 + 7 * r * r) * p / (2 * h) - 3 * r * dp / 2 + 3 * r * matter(r) / h**3,
        ]

    b = e.amplification()
    means = []
    for i in range(2):

        def read(r):
            return np.dot(list(e.taps(r))[i], raw(r))

        def physical(r):
            a, c, *_ = e.weights(r)[i]
            return a * matter(r) + c * fall(r)

        for k in range(2):
            assert integral(lambda r: abs(list(e.taps(r))[i][k])) < b[i][k]
        assert abs(integral(physical) - integral(read)) < 1e-11
        means.append(integral(read))

    def gap(r):
        x = (r - e.U) / e.L
        return 1.5 * x * x * (1 - x) ** 2 * (rest(r) + current(r) / (e.C * r))

    assert abs(means[1] - means[0] - integral(gap)) < 1e-11


def test_predict_without_fitting():
    observed = json.loads(e.OUT.read_bytes())
    result = e.report()
    assert result == observed
    one, two = result["predictions"]
    assert abs(one["eta_times_both_means"] * 2 - two["eta_times_both_means"]) < 1e-12
    assert result["physical_eta"] is result["measured_means"] is None
    trial = result["control"]["readings"]
    assert trial["unchanged"] == [0, 0]
    assert trial["quartic_match"][0] == 0 and trial["quartic_match"][1] > 0
    assert trial["unit"] == trial["rest_only"] == trial["moving_only"] == [1, 1]
    for r in np.linspace(e.U, e.V, 17):
        P, J = e.target(r)
        assert P < 0 and J < 0 and J - 3 * r / (1 - r * r) ** 3 != J
