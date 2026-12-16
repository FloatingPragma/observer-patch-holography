"""Direct sign replay, clock inversion and independent stellar geometry algebra."""

import json
from math import tanh, sqrt, exp, pi

import numpy as np
import pytest
import sympy as s

from . import sky_clock as c


def test_blind_power():
    fresh = c.report()
    stored = json.loads(c.OUT.read_text())
    for a, b in zip(fresh["observations"], stored["observations"], strict=True):
        assert abs(a["uniform"]["power"] - b["uniform"]["power"]) < 2e-7
        n = a["N"]
        stop, trial = c.signs.trials(a["width"], n)
        h2 = c.signs.read(n, trial["blank_chance"], np.array(trial["agree"]))
        E = pi * (h2 @ (c.signs.ORIGIN + stop / n)) / n
        assert a["radius"] * a["uniform"]["power"] == pytest.approx(E, abs=2e-8)
        assert abs(a["unpaired"]) < 1e-8
    for g in range(0, 20, 5):
        group = fresh["observations"][g : g + 5]
        assert np.ptp([a["axial"]["power"] * a["radius"] ** 3 for a in group]) < 1e-8
        assert group[0]["axial"]["power"] > 7 * group[-1]["axial"]["power"]
    assert abs(fresh["frozen"]["uniform"]["power"]) < 2e-8
    with pytest.raises(ValueError):
        c.sky(1 / 80, 10240, 0.5)


def test_frozen_half_baseline():
    for n in (960, 1280):
        for w in c.signs.p.WIDTHS:
            for r in c.RADII:
                sky = c.sky(w, n, r, rate=0)
                for key in ("uniform", "marked", "axial"):
                    assert sky[key]["agreement"] == 0.5
                    assert sky[key]["power"] == 0


def test_translated():
    for x in c.RADII:
        pair = [c.sky(1 / 80, 960, x, shift=k / 32) for k in (-1, 1)]
        lo, hi = pair
        if x == c.echo.MIDDLE:
            assert lo["moved"] > hi["moved"] and lo["corrected"] < hi["corrected"]
        assert hi["uniform"]["power"] == pytest.approx(lo["uniform"]["power"], abs=1e-7)
        assert hi["marked"]["power"] / lo["marked"]["power"] == pytest.approx(
            17 / 15, abs=1e-8
        )
        for obs in pair:
            caps = c.echo.six_marks.from_launch(960, 1 / 80, obs["shift"])
            expected = c.echo.six_marks.infer(caps)[0][1]
            assert obs["marked"]["power"] * x == pytest.approx(expected, abs=1e-8)


def test_other_epochs_and_changed_menu():
    for r in c.RADII:
        mid = c.sky(1 / 80, 960, r)
        for t in (0.45, 0.55):
            data = c.sky(1 / 80, 960, r, epoch=t)
            assert data["marked"]["calibrated"] == pytest.approx(
                mid["marked"]["power"], abs=1e-7
            )
            assert data["marked"]["power"] / mid["marked"]["power"] == pytest.approx(
                1 / (2 * t) ** 2
            )
            assert data["corrected"] == pytest.approx(mid["marked"]["power"], abs=1e-7)
        if r == c.echo.MIDDLE:
            assert 0.58 < mid["moved"] / mid["corrected"] < 0.70


def test_actual_late_echo_fails_equal_response():
    a = c.return_control()
    p = a["blank"]
    assert abs(c.echo.polynomial(p)) < 2e-16
    assert a["tide_only"] > 0 and a["apparent_clock"] > 0 > a["apparent_rod"]
    assert a["equal_response_test"] > 0 > a["expected_per_positive_unit"]
    assert a["frames"][0] > 0 > a["frames"][1]
    assert a["tide_only"] == pytest.approx(0.626327, abs=0.000001)
    assert np.diff(a["log_slopes"])[0] > 0 > np.diff(a["log_slopes"])[1]


def test_area_and_release_from_line_element():
    r, t, a, b = s.symbols("r t A B", positive=True)
    w = r - t * b
    # In log m, w coordinates before diagonalizing. R=w+tB suffices at first order.
    g = s.Matrix(
        [
            [
                -(1 - 2 * t * a / w) + w**2 * (1 + 2 * t * b / w),
                w * (1 + 2 * t * b / w),
            ],
            [w * (1 + 2 * t * b / w), 1 + 2 * t * b / w],
        ]
    )
    n2 = -g[0, 0]
    F = g.inv()[1, 1]

    def dot(u):
        return s.factor(s.diff(u, t).subs(t, 0))

    assert s.simplify(-r * dot(F) / 2 - c.mass(r, a, b)) == 0
    assert s.simplify(dot(n2) / (2 * (1 - r * r)) + a / (r * (1 - r * r))) == 0
    assert (
        s.simplify(r * r * dot(F * s.diff(n2, r) / (2 * n2)) - c.release(r, a, b)) == 0
    )
    # Static Einstein projections from the areal forms, independently of the sign test.
    h = 1 - r * r
    area = h - 2 * t * c.mass(r, a, b) / r
    n = s.log(h) / 2 - t * a / (r * h)
    Fp = s.diff(area, r)
    np_ = s.diff(n, r)
    rho = dot((1 - area) / r**2 - Fp / r)
    pt = dot(area * (np_**2 + s.diff(np_, r) + np_ / r) + Fp * (np_ + 1 / r) / 2)
    z = s.Symbol("z")
    f0, f1 = c.frames(r, a, b, z)
    assert s.factor(rho - f0) == 0
    assert s.factor((1 + z * z) * rho + z * z * pt - f1) == 0


def test_clock_design_and_degeneracy():
    r, z = c.echo.MIDDLE, c.echo.ZMAX / 3
    design = c.design(r, z)
    assert abs(np.linalg.det(design)) > 1e-7

    # Direct proper threshold on a conformally changed geometry at fixed areal radius.
    def rates(t):
        w = r + t
        n = sqrt(1 - w * w) * exp(-t / w)
        return np.log(c.echo.probabilities(w, z * sqrt(1 - r * r) / n))

    h = 0.0001
    measured = (rates(-2 * h) - 8 * rates(-h) + 8 * rates(h) - rates(2 * h)) / (12 * h)
    np.testing.assert_allclose(design[:, 1], measured, atol=3e-10)
    for a, b, g in ((1, 1, 0), (-0.8, 0.5, 0.3), (0, 0, 0.02)):
        result = c.recover(r, z, design @ [(a + b) / 2, (a - b) / 2, g])
        np.testing.assert_allclose(result, [a, b, g], atol=2e-10)
    # An unknown fractional duration drift exactly impersonates the opposite mode plus gain.
    drift = np.array([2 * j * z / tanh(j * z) for j in (1, 2, 3)])
    np.testing.assert_allclose(
        c.recover(r, z, drift), [r * (1 - r * r), -r * (1 - r * r), 2], atol=2e-10
    )
    for a, b in ((1, 0), (0, 1)):
        rest, boost = c.frames(r, a, b, 1)
        assert rest * boost < 0


def test_volume_clock_and_holdout():
    from scipy.integrate import quad

    u, v = c.echo.INNER, c.echo.OUTER
    for a, b in ((1, 1), (0.25, 0.75), (0, 0)):
        integral = quad(lambda r: r * c.mass(r, a, b) * c.echo.y(r) ** 3, u, v)[0]
        assert integral / (c.echo.y(v) - c.echo.y(u)) == pytest.approx(
            c.volume(u, v, a, b)
        )
    r = 0.375

    # An alternative tide outside the class can always agree at three rates.
    def other(z):
        return np.array([c.echo.profile(j * z, lambda x: x**4) for j in (1, 2, 3)])

    z = 0.026
    dummy = np.linalg.solve(c.design(r, z), other(z))
    assert np.max(abs(c.design(r, z / 2) @ dummy - other(z / 2))) > 1e-9
