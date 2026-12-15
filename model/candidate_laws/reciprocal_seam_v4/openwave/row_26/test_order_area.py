"""Independent metric and finite-order controls for one central radar chart."""

import json
from math import exp, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import order_area as survey


def test_receipt_and_source():
    actual = survey.report()
    saved = json.loads(survey.OUT.read_text())
    for name, values in actual["controls"].items():
        assert values == pytest.approx(saved["controls"][name], abs=1e-9)
    for row, old in zip(actual["targets"], saved["targets"], strict=True):
        for key in row:
            assert row[key] == pytest.approx(old[key], rel=1e-9)

        # From C's weighted central slopes alone, compare the ordinary arm.
        def cap(r):
            q = sqrt(1 - r * r)
            m = 0.5 / q
            return r / (2 * q) * survey.pulse.clock(m * r, row["width"], m - 0.5)

        assert cap(survey.V) - cap(survey.U) == pytest.approx(row["eta_volume"][0])
        assert row["eta_release"][1] > 1.7 * row["eta_release"][0]
    assert actual["blank_order"] == pytest.approx(saved["blank_order"])
    assert 0.5 * exp(survey.RIGHT + survey.DT + 0.01) < 0.99
    assert 0.5 * exp(-survey.RIGHT - survey.DT - 0.01) > 0.01
    assert 0.5 * exp(survey.DT + 0.01 - survey.LEFT) < 0.4875
    assert 0.5 * exp(-survey.DT - 0.01 + survey.LEFT) > 0.5125


def test_finite_pair_contrast():
    for a in (survey.LEFT, survey.RIGHT):
        for h in (0.02, 0.01):

            def probability(k):
                # Angular cutoff by integrating the hyperbolic geodesic distance.
                def edge(z):
                    return (
                        np.cosh(k * a) ** 2 - np.sinh(k * a) ** 2 * z - np.cosh(k * h)
                    )

                return (1 - brentq(edge, -1, 1)) / 2

            def log_rate(t):
                return np.log(survey.order(h, a, 1 + t))

            assert probability(1.2) == pytest.approx(survey.order(h, a, 1.2), abs=2e-14)
            p = survey.control("same_counts", 0, a, h)[1]
            assert (log_rate(1e-5) - log_rate(-1e-5)) / 2e-5 == pytest.approx(
                p, abs=2e-9
            )
            assert 0 < p - survey.control("same_counts", 0, a)[1] < h * h / 6
    with pytest.raises(ValueError):
        survey.order(0.3, 0.1)


def test_static_shell_and_pressure():
    # Evaluate stationary geodesic release and recover both moving endpoints
    # directly in two supplied metrics having exactly the same point counts.
    def read(t, a):
        k = 1 + t
        ratio = np.sinh(k * a) / (k * np.sinh(a))
        area = np.tanh(a) * np.sqrt(ratio)
        lapse = 1 / (np.cosh(a) * np.sqrt(ratio))
        dl = 0.5 * (k / np.tanh(k * a) - 1 / np.tanh(a))
        da = area * (1 / np.tanh(a) - np.tanh(a) + dl)
        acceleration = da * (np.tanh(a) + dl) / lapse**2
        return area, lapse, acceleration

    def inward(t, a):
        area, _, acc = read(t, a)
        return area**2 * (area - acc)

    def volume(t):
        def bound(r):
            return brentq(lambda a: read(t, a)[0] - r, 0.1, 0.7, xtol=1e-14)

        def integrand(a):
            r, n, _ = read(t, a)
            assert n * r == pytest.approx(np.tanh(a) / np.cosh(a))
            return 4 * pi * n * r * r

        return quad(integrand, bound(survey.U), bound(survey.V))[0]

    h = 1e-4
    results = survey.report()["controls"]
    expected = results["same_counts"]
    assert (volume(h) - volume(-h)) / (2 * h) == pytest.approx(
        expected["shell_estimate"], abs=1e-8
    )
    estimate = (
        quad(
            lambda x: (1 - x**2) ** 2
            * (
                inward(h, survey.MID + x * survey.HALF)
                - inward(-h, survey.MID + x * survey.HALF)
            )
            / (2 * h),
            -1,
            1,
        )[0]
        * 15
        / 16
    )
    assert estimate == pytest.approx(expected["release_estimate"], abs=1e-8)
    unit = results["unit_mass"]
    assert unit["release_estimate"] == pytest.approx(1, abs=5e-11)
    assert unit["shell_estimate"] == pytest.approx(
        4 * pi * (1 / sqrt(0.75) - 1 / sqrt(15 / 16)), abs=5e-11
    )


def test_time_dependent_and_density_controls():
    # At fixed areal r the conformal family gives
    # D = r²(1−2r²)∂r g + 2r³g − r³∂TT g/q² for g=r²f(T).
    def weighted(mean_f, f_tt):
        def value(x):
            r = np.tanh(survey.MID + x * survey.HALF)
            return (1 - x * x) ** 2 * (
                2 * r**3 * (1 - r * r) * mean_f - r**5 * f_tt / (1 - r * r)
            )

        return quad(value, -1, 1)[0] * 15 / 16

    rows = survey.report()["controls"]
    motion = rows["same_section"]
    assert motion["shell_estimate"] == pytest.approx(0.0, abs=1e-12)
    assert motion["release_estimate"] == pytest.approx(
        weighted(1 / 7, 2 / survey.DT**2)
    )
    assert rows["density_drift"]["release_estimate"] == pytest.approx(weighted(1, 0))
    assert rows["density_drift"]["shell_estimate"] < -0.18
