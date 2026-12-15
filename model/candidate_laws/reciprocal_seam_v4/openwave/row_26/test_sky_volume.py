"""Independent angular, induced metric and finite aperture checks."""

import json
from math import atanh, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import sky_volume as a


def test_signed_readings_and_whole_balls():
    fresh = a.report()
    old = json.loads(a.OUT.read_text())
    for t, s in zip(fresh["trials"], old["trials"], strict=True):
        assert abs(t["mean"]) < 1e-11 and t["contrast_error"] < 3e-8
        assert t["energy"] == pytest.approx(s["energy"], abs=2e-10)
        for row, saved in zip(t["balls"], s["balls"], strict=True):
            assert abs(row["both"] - row["corrected_target"]) < 2e-11
            assert abs(row["both"] - saved["both"]) < 2e-11
        enclosing = [r for r in t["balls"] if r["radius"] >= 0.25]
        for lo, hi in zip(enclosing[::3], enclosing[2::3], strict=True):
            factor = 1 / sqrt(1 - hi["radius"] ** 2) - 1 / sqrt(1 - lo["radius"] ** 2)
            assert (hi["both"] - lo["both"]) / factor == pytest.approx(
                t["energy"], abs=1e-10
            )
            assert abs(hi["wald"]) < 1e-18
            assert hi["raw"] < hi["both"]
    small = fresh["trials"][0]["balls"][6]
    assert small["raw"] < 0 < small["both"]


def test_opposite_sign_twins():
    pos, neg = [a.pair_control(s) for s in (1, -1)]
    assert abs(pos["energy"] - neg["energy"]) < 2e-9
    assert pos["blank"] != neg["blank"]
    for k in ("cap", "endpoint", "raw", "polar"):
        assert pos["middle"][k] == pytest.approx(neg["middle"][k], abs=2e-9)
    assert pos["middle"]["wald"] < 1e-15
    assert pos["middle"]["both"] - neg["middle"]["both"] > 0.005
    for t in (pos, neg):
        for place in ("middle", "enclosing"):
            assert abs(t[place]["both"] - t[place]["corrected_target"]) < 1e-11
    assert pos["enclosing"]["both"] == pytest.approx(neg["enclosing"]["both"], abs=2e-9)


def test_spline_against_signed_pairs():
    from scipy.interpolate import BSpline

    stops, c, agreements, _, _ = a.records(960, 1 / 80, 0)
    profile = a.Profile(960, 1 / 80)
    sobs = a.signs.ORIGIN + stops / 960
    basis = BSpline.basis_element(np.arange(-2, 3), extrapolate=False)
    window = np.array([0.491, 0.493, 0.5041])
    b = np.nan_to_num(basis(960 * (window[:, None] - sobs)))
    observed = b @ a.signs.read(960, c, agreements) @ b.T
    np.testing.assert_allclose(
        observed, np.outer(profile.curve(window), profile.curve(window)), atol=5e-9
    )
    with pytest.raises(ValueError):
        a.Profile(960, 1 / 80, degree=2)


@pytest.mark.parametrize("degree", [3, 5])
def test_integrated_cap_and_deficit(degree):
    f = a.Profile(960, 1 / 80, degree=degree)
    for t, r in ((0.496, 1 / 128), (0.5, 1 / 64), (0.504, 0.25)):
        row = a.ball(f, t, r)
        y = 1 / sqrt(1 - r * r)
        lo, hi = t * y * (1 - r), t * y * (1 + r)

        def integral(fun):
            return (
                pi
                * quad(
                    lambda s: fun(s) * f.at(s) ** 2,
                    lo,
                    hi,
                    epsabs=1e-12,
                    points=[x for x in f.partition if lo < x < hi],
                    limit=200,
                )[0]
            )

        assert integral(lambda s: (s - lo) * (hi - s) / (2 * t)) == pytest.approx(
            row["cap"], abs=2e-12
        )
        shortfall = integral(lambda s: (s - t * t / s) ** 2 / (4 * t))
        assert row["cap"] - row["raw"] == pytest.approx(shortfall, abs=2e-12)


def test_physical_volume_at_fixed_rim():
    # Vary the full metric on the static slice. Find the new outer coordinate
    # numerically, independently of the trace and endpoint calculation.
    from scipy.optimize import brentq

    f = a.Profile(960, 1 / 80, degree=5)
    t, R = 0.496, 1 / 128
    row = a.ball(f, t, R)

    def volume(eps):
        def radius(x):
            r = np.tanh(x)
            p, _, _, u = f.radial(t, x)
            return r * sqrt(1 + 2 * eps * (p + u / 3))

        edge = brentq(
            lambda x: radius(x) - R, 0.6 * atanh(R), 1.4 * atanh(R), xtol=1e-15
        )

        def integrand(x):
            r = np.tanh(x)
            p, v, c, u = f.radial(t, x)
            lapse = 2 * p + 2 * u / 3 + (c - u) / r**2
            tangent = (
                r * r * (-1 + 2 * eps * lapse)
                - 2 * eps * r * v
                + 1
                + 2 * eps * (p + u / 3)
            )
            return radius(x) ** 2 * sqrt(tangent)

        nodes = np.abs(np.log(f.partition / t))
        return quad(
            integrand, 0, edge, epsabs=1e-16, epsrel=5e-12, points=nodes[nodes < edge]
        )[0]

    def diff(e):
        return (volume(e) - volume(-e)) / (2 * e)

    assert (4 * diff(5e-9) - diff(1e-8)) / 3 == pytest.approx(row["both"], abs=3e-11)


def test_centre_control():
    p = a.Profile(960, 1 / 80, degree=5)
    t = 0.496
    f, g, h = [float(p.curve(t, nu=i)) for i in range(3)]
    limit = 2 * pi * t * t * (t * t * (g * g + 2 * f * h / 3) + 2 * t * f * g)

    def value(x):
        _, _, c, u = p.radial(t, x)
        return (c - u) / np.tanh(x) ** 2

    assert (4 * value(0.00005) - value(0.0001)) / 3 == pytest.approx(limit, rel=2e-5)
