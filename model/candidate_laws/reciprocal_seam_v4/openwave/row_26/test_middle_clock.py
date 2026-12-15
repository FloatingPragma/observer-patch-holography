"""Differentiate physical clock and volume integrals independently."""

import json
from math import atanh, exp, log, sqrt

import numpy as np
from scipy.integrate import quad

from . import middle_clock as a


def test_report_and_signs():
    data = json.loads(a.OUT.read_bytes())

    def rounded(x):
        return round(float(x), 10)

    expected = json.loads(json.dumps(a.report()), parse_float=rounded)
    assert json.loads(a.OUT.read_bytes(), parse_float=rounded) == expected
    assert data["measured_clock"] is None and data["calibrated_eta"] is None
    gain = 2162 / 165
    assert abs(gain - data["gain"]) < 1e-13
    np.testing.assert_allclose(
        [r["eta_times_required_response"] for r in data["conditional"]],
        [46.522853842, 93.045707684],
        atol=1e-9,
        rtol=0,
    )
    for method in ("clock", "count"):
        cases = data["controls"]
        assert np.max(abs(np.array(cases["unit"][method]) - gain)) < 1e-11
        for name in ("varying_mass", "lapse_gradient"):
            m, n = cases[name][method]
            assert m < gain < n
    assert cases["density_only"]["clock"] == [0, 0]
    np.testing.assert_allclose(cases["density_only"]["count"], gain, rtol=0, atol=1e-11)
    for side in data["bands"]:
        assert side["last_echo"] < 0.13
        assert side["latest_count"] < 0.13
        assert abs(side["tag_multiplier"] - side["echo_multiplier"] - 1) < 1e-12


def test_changed_geometry():
    # On the finite control use exact areal clocks and geodesics
    # with an unrelated lapse and spatial change. No vacuum equations.
    def m(r):
        return 1 + 0.1 * r * r

    def n(r):
        return 2 * (r - a.W) + r * r - a.W**2

    def density(r):
        return 1 + 2 * r

    def fixed(r):
        return sqrt(1 - r * r)

    for band in a.BANDS:
        lo, h = band
        distance = atanh(h) - atanh(lo)

        def rows(t):
            def flight(x):
                return 1 / sqrt(1 - x * x - 2 * t * m(x) / x)

            def lapse(x):
                return fixed(x) * exp(t * n(x))

            def total(f):
                return quad(f, lo, h)[0]

            def dark(x):
                return x * x * density(x) * flight(x)

            echo = 2 * lapse(a.W) * total(lambda r: flight(r) / lapse(r))

            # Sample stations by blank optical distance.
            def integrals(x):
                r = np.tanh(x)
                probability = 1 / (1 + 10 * r * (1 - r * r))
                tag = log((lapse(r) / lapse(a.W)) / (fixed(r) / fixed(a.W)))
                return probability, (1 + probability) * tag

            norm, signal = [
                quad(lambda x: integrals(x)[j], atanh(lo), atanh(h))[0] for j in (0, 1)
            ]
            read = (distance * log(echo / (2 * fixed(a.W) * distance)) + signal) / norm
            count = total(lambda x: dark(x) * (lapse(x) + 10 * x * fixed(x) ** 3))
            between = total(lambda x: dark(x) * lapse(x))
            return np.array([read, count, between])

        step = 1e-6
        clock_rate, delta, _ = (rows(step) - rows(-step)) / (2 * step)
        assert abs(clock_rate - a.clock(band, m, n)) < 1e-8
        assert abs(delta / rows(0)[2] - a.volume(band, m, n, density)) < 1e-8


def test_rest_only_passes_with_wrong_release():
    # m is exactly the target. Alter n by smooth pinned lobes of zero
    # weighted mean on the inner band. Suppressing the boost sign is decisive.
    lo, hi = a.BANDS[0]

    def bump(x):
        return ((x - lo) * (hi - x) / (hi - lo) ** 2) ** 3

    def f(x):
        return a.weight(x) * bump(x)

    mid = a.integral(lambda x: x * f(x), (lo, hi)) / a.integral(f, (lo, hi))

    def lapse(x):
        return a.c(hi) - a.c(x) + (x - mid) * bump(x)

    assert abs(a.clock((lo, hi), lambda x: 1, lapse) - a.c(hi) - 10) < 1e-11

    # Here D-1 = r² q² times the extra lapse derivative.
    def derivative(x):
        return bump(x) * (1 + 3 * (x - mid) * (1 / (x - lo) - 1 / (hi - x)))

    assert derivative(mid) > 0 and derivative(lo + 0.01) < 0
