"""Move the physical rims in a fixed optical chart and check all signs."""

import json
from math import exp, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import lapse_survey as s


def trial(step, constant, core):
    def factor(x):
        return exp(step * s.profile(x, constant, core))

    def rim(r):
        return brentq(lambda x: x * factor(x) - r, r - 0.01, r + 0.01, xtol=1e-15)

    def sample(r):
        x = rim(r)
        vol = quad(
            lambda u: u * u * factor(u) ** 3 / s.q(u),
            0,
            x,
            points=(s.U / 2, 3 * s.U / 4),
            epsabs=1e-14,
            epsrel=1e-13,
        )[0]
        grad = step * (-constant * x / s.q(x) - 1 / x**2 - 2)
        F = s.q(x) ** 2 * (1 + x * grad) ** 2
        pull = r * r * F * (-x / s.q(x) ** 2 + grad) / (factor(x) * (1 + x * grad))
        return vol, F, pull

    return np.array(list(map(sample, s.RADII)))


def test_area_and_pull():
    data = s.report()
    saved = json.loads(s.OUT.read_text())
    pulse = json.loads(s.PULSE.read_text())
    for name, entry in data["pulse"].items():
        cap = pulse[name]["caps"]
        for key, value in entry.items():
            np.testing.assert_allclose(value, saved["pulse"][name][key], rtol=1e-9)
        np.testing.assert_allclose(
            np.negative(cap["slopes"]), entry["eta_delta_area_fixed_volume"], rtol=1e-9
        )
        h = 1e-7
        c = s.contrast()["best"]
        hi, lo = (trial(t, c, entry["core"]) for t in (h, -h))
        vol, F, pull = ((hi - lo) / (2 * h)).T
        r = np.array(s.RADII)
        np.testing.assert_allclose(
            vol,
            1 / np.sqrt(1 - r * r) - cap["normal_integral"] / cap["static_energy"],
            atol=1e-9,
        )
        np.testing.assert_allclose(-r * F / 2, 1, atol=1e-8)
        np.testing.assert_allclose(pull, saved["release_per_T"], atol=1e-8)
        assert pull[0] < 0 and pull[2] > 4


def test_clock_contrast_and_finite_pairs():
    saved = json.loads(s.OUT.read_text())
    ic = s.contrast()
    for key, z in ic.items():
        assert abs(saved["slopes_per_T"][key] - z) < 1e-11

    def residual(r):
        return s.collar(r, ic["best"]) / s.q(r) ** 2 + 1 / (r * s.q(r) ** 2)

    np.testing.assert_allclose(
        np.diff([residual(r) for r in s.RADII]), [-ic["minimum"], ic["minimum"]]
    )
    assert ic["minimum"] > 1.159 and ic["sign_minimum"] > 10.16
    np.testing.assert_allclose(s.target(0), [s.W**2 / (1 + s.q(s.W)) ** 2] * 2)
    np.testing.assert_allclose(s.target(saved["step"]), saved["target_middle"])
    windows = []
    for a, b in s.BANDS:

        def lapse(x):
            return sqrt(1 - x * x - 2 * saved["step"] / x)

        j = quad(lambda x: 1 / (x * lapse(x)), a, b)[0]
        z = lapse(b) / lapse(a)
        windows.append([s.infer(a, b, j + t, z * exp(t)) for t in (1e-5, -1e-5)])
    assert windows[0][1][1] < 0.03745 < 0.03769 < windows[1][0][0]
