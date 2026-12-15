"""Independent time-dependent connection and propagation checks."""

import json
from math import log

import numpy as np
import pytest
from scipy.integrate import quad
import sympy as s

from . import sky_tide as a


def test_from_curvature():
    # Derive the base scalar curvature from the connection rather than using a
    # radial stress equation. log(lapse) and F are independent smooth functions.
    t, r, e = s.symbols("t r e", real=True)
    H = 1 - r**2
    P = s.Function("P")(t, r)
    M = s.Function("M")(t, r)
    N2, F = H * (1 + 2 * e * P), H - 2 * e * M / r
    var = [t, r]
    g = [-N2, 1 / F]

    def d(i, j, k):
        return s.diff(g[i], var[k]) if i == j else 0

    def gamma(i, j, k):
        return (d(i, j, k) + d(i, k, j) - d(j, k, i)) / (2 * g[i])

    # R^t_{rtr} / g_rr is R_base/2.
    curvature = s.diff(gamma(0, 1, 1), t) - s.diff(gamma(0, 0, 1), r)
    curvature += sum(
        gamma(0, 0, k) * gamma(k, 1, 1) - gamma(0, 1, k) * gamma(k, 0, 1)
        for k in range(2)
    )
    box = -sum(gamma(1, k, k) / g[k] for k in range(2))
    C3 = (1 - F) / r**2 + box / r + curvature / g[1]
    assert s.simplify(C3.subs(e, 0)) == 0
    Z3 = H * s.diff(C3, e).subs(e, 0)
    D = r**2 * s.diff(gamma(1, 0, 0) / N2, e).subs(e, 0)
    q = s.sqrt(H)
    B = q * D / r**3 + (1 - 2 * r**2) * M / (r**3 * q)
    assert (
        s.simplify(s.diff(B, r) + Z3 / (r * q) + (M - s.diff(M, t, 2)) / (r**2 * q**3))
        == 0
    )


def test_signs_clocks_and_windows():
    data = a.report()
    old = json.loads(a.OUT.read_text())
    for src, saved in zip(data["source"], old["source"], strict=True):
        assert src["integrated_tail_per_gain"] == pytest.approx(
            saved["integrated_tail_per_gain"], abs=1e-8
        )
    for r in np.linspace(0.25, 0.5, 21):
        for t in (-0.05, 0, 0.05):
            rec = a.clock(r, t)
            x, y = rec["early"], rec["late"]
            assert (y - x) / (y + x) == pytest.approx(r)
            assert log(4 * x * y) / 2 == pytest.approx(t)
            assert 0.125 < x < 0.4875 < 0.5125 < y < 0.99
            assert rec["stops"][1] <= a.sky_tensor.sign.guide.HORIZON
    with pytest.raises(ValueError):
        a.band(0.5, 1.0)


def test_null_and_gain():
    for row in a.report()["bands"]:
        u, v = [row[k]["radius"] for k in ("inner", "outer")]
        w = row["target_per_mass"]
        val = quad(lambda r: 6 * a.q(r) / r**4, u, v)[0]
        assert val == pytest.approx(w)
        assert row["positive_offset"] > 0
        assert row["weight_ratio"] > (v / u) ** 2
        assert row["null_at_inner_match"] == pytest.approx(
            row["weight_ratio"] + row["positive_offset"]
        )
        e = row["release_error_floor"]
        np.testing.assert_allclose(row["null_optimal"], [1 - e, 1 + e], atol=1e-14)
        assert 0 < row["joint_error_floor_if_static"] < e
        # The one-slice change in mass has the sign and magnitude needed to
        # offset the entire target despite zero spatial and release errors.
        z = quad(lambda r: (-6 * a.q(r) ** 4 / r**2) / (r**2 * a.q(r) ** 3), u, v)[0]
        assert z == pytest.approx(-w)


def test_compact_time_average():
    # Move both derivatives onto a normalized smooth-enough time window.
    d = 0.05

    def density(t):
        return 15 / (16 * d) * (1 - (t / d) ** 2) ** 2

    def dd(t):
        return 15 / (16 * d**3) * (12 * (t / d) ** 2 - 4)

    def g(t):
        return np.exp(t) + t**3

    def h(t):
        return np.exp(t) + 6 * t

    assert quad(density, -d, d)[0] == pytest.approx(1)
    assert quad(lambda t: dd(t) * g(t), -d, d)[0] == pytest.approx(
        quad(lambda t: density(t) * h(t), -d, d)[0], abs=3e-12
    )
