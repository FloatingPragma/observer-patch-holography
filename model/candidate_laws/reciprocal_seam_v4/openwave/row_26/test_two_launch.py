"""Check the contrasts with direct rays in finite comparison metrics."""

import json
from math import exp, sqrt

import numpy as np
from scipy.integrate import quad

from . import two_launch as x


def trace(t, sine, left, right, residual):
    def ray(r):
        mu, h = residual(r)
        lapse = sqrt(1 - r * r) * exp(t * (x.c(x.U) + h - x.c(r) * (1 + mu)))
        radial = sqrt(1 - r * r - 2 * t * (1 + mu) / r)
        z = sine * x.U * lapse / (sqrt(1 - x.U**2) * r)
        return z / (r * radial * sqrt(1 - z * z))

    return quad(ray, left, right, epsabs=1e-13)[0]


def test_angles_and_certificate():
    saved = json.loads(x.OUT.read_text())
    data = x.report()
    for name in (
        "target_delta_phi",
        "mimic_delta_phi",
        "held_log_spacing",
        "mimic_mix",
        "mimic_estimates",
    ):
        np.testing.assert_allclose(data[name], saved[name], atol=1e-11, rtol=0)
    for i, (a, b) in enumerate(x.BANDS):
        p = data["panels"][i]
        for key in p:
            assert abs(p[key] - saved["panels"][i][key]) < 1e-10
        assert p["lower"] < p["K"] < p["upper"]
        assert abs(x.estimate(data["target_delta_phi"][i], p) - 1) < 1e-11
        for profile in (
            lambda r: (0, 0),
            lambda r: x.mimic(r, data["mimic_mix"]),
            lambda r: (r - x.U, -0.28 * (r - x.U)),
        ):
            dt = 1e-6
            shifts = [
                (trace(dt, s, a, b, profile) - trace(-dt, s, a, b, profile)) / (2 * dt)
                for s in (1 / 3, 1 / 2)
            ]
            np.testing.assert_allclose(
                shifts, x.shifts(a, b, profile), rtol=0, atol=3e-9
            )


def test_one_launch_misses_and_saturation():
    d = x.report()
    assert 0 < d["mimic_mix"] < 1
    delta = np.subtract(d["mimic_delta_phi"], d["target_delta_phi"])
    assert np.max(np.abs(delta[:, 1])) < 1e-12
    assert abs(delta[0, 0]) > 0.01
    assert d["mimic_estimates"][0] < d["mimic_estimates"][1] - 0.1
    # Positive rest sign with a descending h. The boosted sign still holds
    # since C(r)/9 >= 8/27 > .28. The upper band must have the larger value.
    lo, hi = [
        x.estimate(x.shifts(a, b, lambda r: (r - x.U, -0.28 * (r - x.U))), p)
        for (a, b), p in zip(x.BANDS, d["panels"], strict=True)
    ]
    assert 1 < lo < hi


def test_shape_is_independent_of_strength():
    import pytest

    data = x.report()
    cumul = np.cumsum(data["target_delta_phi"], axis=0)
    for s in [0, 0.6, 1, 1.5]:
        got = x.compare(*(s * cumul))
        assert abs(got["inner"] - s) < 1e-10 and abs(got["outer"] - s) < 1e-10
    # Arbitrary independent errors at all four cumulative readings.
    import itertools

    eps = 1e-6
    for signs in itertools.product((1, -1), repeat=4):
        got = x.compare(*(cumul + eps * np.array(signs).reshape(2, 2)), error=eps)
        assert got["middle_lower"] <= 1 <= got["middle_upper"]
    alternative = x.compare(*np.cumsum(data["mimic_delta_phi"], axis=0), error=eps)
    assert alternative["inner"] < 0.86 and abs(alternative["outer"] - 1) < 1e-10
    with pytest.raises(ValueError):
        x.compare([1, 2], [3, np.nan])
    with pytest.raises(ValueError):
        x.compare([1, 2], [3, 4], error=-1)
