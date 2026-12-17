"""Check the local signs, the two spectral readers and the scope of the comparison."""

import json
from math import comb, pi

import numpy as np
from scipy.linalg import toeplitz

from . import guide_wien as g


def saved():
    return json.loads((g.HERE / "guide_wien.json").read_text())


def recurrence():
    # Independent of the sampled probabilities. Central binomials come
    # from the two compressed swap resolvents.
    w = [1.0, -0.25 - 0.5j]
    for j in range(1, 386):
        b = comb(2 * j, j) / 4**j
        w.extend([-b * b / (4 * j - 2), -b * b / (4 * j + 4)])
    return np.array(w[:771])


def cell_sum(x, n=768):
    """Use a power-series antiderivative on every outer cell."""
    w = recurrence()
    h = n + 0.5
    pivot = n // 2
    s = np.arange(1, pivot + 1) / h
    q = 1j * x / (2 * pi)
    inner = np.dot(w[1 : pivot + 1], ((1 - s) / (1 + s)) ** q)
    z = (1 - (np.arange(pivot, n) + 0.5) / h) / 2
    # z <= 1/4. The endpoint primitive at z=0 vanishes.
    coef = 1.0
    series = 0j
    for k in range(64):
        series += coef * z**k / (k + 1 + q)
        coef *= (q + k) / (k + 1)
    integral = z ** (1 + q) * series
    outer = -2 * h * np.dot(w[pivot + 1 : n + 1], np.diff(np.r_[integral, 0]))
    return pi * h * (0.5 + (inner + outer).real)


def test_signed_transform_and_orientation():
    e, d = g.signs()
    np.testing.assert_allclose(e * d, recurrence(), rtol=0, atol=2e-14)
    receipt = saved()
    a = receipt["interval"]["768"]["integral"]
    np.testing.assert_allclose(
        [cell_sum(i) for i in range(1, 9)], a["emission"], rtol=0, atol=2e-9
    )
    np.testing.assert_allclose(
        [cell_sum(-i) for i in range(1, 9)], a["absorption"], rtol=0, atol=2e-9
    )
    assert max(abs(1 - b) for b in a["beta"]) < 0.00005
    assert a["direct_max"] == 0
    for x, jac, height in zip(a["peak"], [0, 2], a["peak_height"], strict=True):
        d = np.arctanh(1 / 768.5) / pi

        def rate(u, jac=jac, d=d):
            return u**jac * (2 * np.sin(d * u / 2) / d) ** 2 * cell_sum(u)

        np.testing.assert_allclose(rate(x), height, rtol=2e-8)
        assert rate(x - 0.001) < height and rate(x + 0.001) < height
    assert a["outside_band"][0] > a["peak_height"][1]
    assert a["outside_band"][1] > a["peak_height"][0]
    assert receipt["controls"]["EE"]["peak"][1] == 8
    assert receipt["controls"]["uniform"]["emission"][2] < 0
    assert receipt["controls"]["reflected"]["beta"][0] < 0


def test_actual_clock_and_comparison():
    receipt = saved()
    fresh = g.collect()
    for n in [96, 192, 384, 768]:
        for k in ["point", "integral"]:
            for fld in ["peak", "thermometer_peaks", "beta"]:
                np.testing.assert_allclose(
                    fresh["interval"][n][k][fld],
                    receipt["interval"][str(n)][k][fld],
                    atol=2e-7,
                    rtol=1e-8,
                )
        for k in ["central_speed", "largest_frequency", "gap"]:
            np.testing.assert_allclose(
                fresh["finite"][n][k], receipt["finite"][str(n)][k], rtol=5e-7
            )
        for k, row in fresh["finite"][n]["apertures"].items():
            ref = receipt["finite"][str(n)]["apertures"][k]
            np.testing.assert_allclose(
                [r["peak"] for r in row], [r["peak"] for r in ref], rtol=2e-7
            )
    r = fresh["finite"][768]["apertures"]
    assert r["4"][1]["end"] and not r["2"][1]["end"]
    assert fresh["finite"][384]["apertures"]["2"][1]["end"]
    assert fresh["error"]["reading"] < 4.5e-7
    ref = fresh["units"]["limit"]
    # Compare against the displayed digits only after prediction.
    assert abs(ref["hz_per_kelvin"] - 5.878925757e10) < 10
    assert abs(ref["metre_kelvin"] - 0.002897771955) < 1e-12


def test_opposite_line_norms_and_clock_derivative():
    # Independent application of the measured clock matrix at two opposite steps.
    n = 192
    w = recurrence()
    C = toeplitz(w[:n])
    c = g.clock.Clock(w, n)
    v = c.u
    counts = np.sum(v.conj() * (C @ v), axis=0).real
    np.testing.assert_allclose(np.log(counts / counts[::-1]), -c.log, atol=3e-9)
    k = np.arange(n) - (n - 1) / 2
    f = k * (1 - (2 * k / n) ** 2)
    dt = 1e-5
    shifted = c.move(f[:, None], np.array([-dt, dt]))
    vel = abs(np.diff(shifted[n // 2])[0] / (2 * dt))
    np.testing.assert_allclose(
        vel, saved()["finite"][str(n)]["central_speed"], rtol=1e-7
    )
