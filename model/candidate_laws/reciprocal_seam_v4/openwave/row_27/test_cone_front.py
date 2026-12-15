"""Recover tidal averages from speeds. Check chart invariance and timing costs."""

import json
import numpy as np
import pytest
import sympy as s

from . import cone_front as f


def test_flights():
    old = json.loads(f.OUT.read_text())
    answer = -np.tanh(f.CENTRE) / 6
    for row in old["surveys"]:
        data = f.survey(row["order"], row["halfwidth"])
        for key, result in data["controls"].items():
            assert result["total"] == pytest.approx(
                row["controls"][key]["total"], abs=1e-10
            )
        c = data["controls"]
        assert c["unit_mass"]["total"] == pytest.approx(1, abs=5e-12)
        for key in ("chart_motion", "conformal"):
            assert abs(c[key]["total"]) < 5e-12
        # Any two of the three readings can miss a nonzero change.
        assert c["same_radial"]["total"] == pytest.approx(answer, abs=0.001)
        assert c["same_radial"]["parts"][1:] == [0, 0]
        for key, i in [("same_tangent_in", 1), ("same_tangent_out", 2)]:
            assert abs(c[key]["total"]) > 0.05
            assert np.count_nonzero(c[key]["parts"]) == 1
            assert c[key]["parts"][i] != 0
    with pytest.raises(ValueError):
        f.window(1.1, 1)
    with pytest.raises(ValueError):
        f.control("unknown", 0.5, 0)


def test_local_cones_from_exact_times():
    # Finite change of arrival time for fixed short coordinate displacement.
    rng = np.random.default_rng(188)
    for a, c, d in rng.normal(size=(30, 3)):
        mu = np.array([0, 1, -1])

        def duration(e):
            k = 1 - e * a
            return (
                e * c * mu + np.sqrt((e * c * mu) ** 2 + k * (1 + e * d * mu**2))
            ) / k

        e = 1e-5
        np.testing.assert_allclose(
            (duration(e) - duration(-e)) / e, f.readings(a, c, d), atol=1e-8
        )


def test_general_metric_including_time_dependence():
    # Polynomial perturbation with an independently differentiated curvature.
    t, x = s.symbols("t x", real=True)
    r = s.tanh(x)
    a = (1 + t) * x**3
    c = (x + t) ** 3
    d = x * t + (1 + x) * t**2
    K = (
        d
        + (
            s.sinh(x) ** 2 * (s.diff(a, x, 2) - 2 * s.diff(c, x, t) + s.diff(d, t, 2))
            - s.sinh(x) * s.cosh(x) * (s.diff(a + d, x) - 2 * s.diff(c, t))
        )
        / 2
    )
    direct = s.lambdify([x, t], r * K / 6, "numpy")
    n = 32
    nodes, v = np.polynomial.legendre.leggauss(n)
    X, T = np.meshgrid(f.CENTRE + f.RADIUS * nodes, 0.05 * nodes)
    values = [s.lambdify([x, t], k, "numpy")(X, T) for k in [a, c, d]]
    dy = f.weights(X, T, 0.05) * f.readings(*values)
    w = np.outer(v, v) * f.RADIUS * 0.05
    rho = f.window((X - f.CENTRE) / f.RADIUS, f.RADIUS)[0] * f.window(T / 0.05, 0.05)[0]
    assert (w * dy).sum() == pytest.approx((w * rho * direct(X, T)).sum(), abs=3e-12)


def test_weighted_integral():
    x, t = s.symbols("x t", positive=True)
    r = s.tanh(x)
    A = 1 / r
    B = 1 / s.sinh(x) ** 2
    L = 1 / s.sinh(x)
    a, c, d = [s.Function(k)(x, t) for k in ("a", "c", "d")]
    two_BK = (
        s.diff(a, x, 2)
        - 2 * s.diff(c, x, t)
        + s.diff(d, t, 2)
        + A * (2 * s.diff(c, t) - s.diff(a + d, x))
        + 2 * B * d
    )
    val = s.diff(L * (s.diff(a, x) - 2 * s.diff(c, t) - A * d), x) + L * (
        s.diff(d, t, 2) - d
    )
    assert s.simplify(s.trigsimp((val - L * two_BK).rewrite(s.exp))) == 0
