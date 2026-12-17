"""Independent tests of the calibrated proper durations and clock measurements."""

from itertools import product
from math import asinh, pi, sqrt

import numpy as np
import pytest

from ...openwave.row_28 import guide_current as theory
from . import joint_time as j
from .test_motion import saved


def test_chord_scale_and_durations():
    # Construct chords from a timelike line embedded as a hyperbola.
    for k in (0.08, 0.7, 1.5, 4.0):
        radius = 1 / sqrt(k)
        for a, b in ((0.2, 1.5), (0.9, 0.31), (2.0, 0.4)):
            t = np.array([0, a, a + b]) / radius
            v = radius * np.column_stack((np.sinh(t), np.cosh(t)))
            e, f = (v[x] - v[y] for x, y in ((1, 0), (2, 1)))
            chords = np.array([sqrt(x[0] ** 2 - x[1] ** 2) for x in (e, f, e + f)])
            p = j.geodesic(chords, np.zeros(3))
            assert p["curvature"] == pytest.approx(k, abs=1e-9)
            np.testing.assert_allclose(
                p["durations"], [a, b, a + b], atol=1e-10, rtol=0
            )
    with pytest.raises(ValueError):
        j.geodesic(np.array([0.3, 0.4, 0.7]), np.array([1e-6] * 3))
    with pytest.raises(ValueError):
        j.geodesic(np.array([0.3, 0.4, 0.68]), np.zeros(3))


def test_static_gain_and_both_shapes():
    from scipy.integrate import quad

    t = np.array([0, 0.3, 0.7])
    d = np.array([0.3, 0.4, 0.7])
    err = np.full(3, 1e-9)
    for c in (-0.27, 0, 0.27):

        def g(s, c=c):
            return 1.2 - s + c * s**2

        m = j.affine(g(t), d, err)
        y = np.linspace(0, 0.7, 1001)
        assert abs(g(y) - (1.2 - m["global_h"] * y)).max() <= m["max_departure"]
        for i, (lo, hi) in enumerate(m["duration_bounds"]):
            assert lo < quad(lambda x: 1 / g(x), t[i], t[i + 1])[0] < hi
    p = j.affine(np.ones(3), d, err, 0)
    assert p["global_h"] == 0
    np.testing.assert_allclose(p["duration_chord"], d[:2])
    # Drop the shape condition. A positive smooth lapse agrees at all
    # three points but changes the proper duration inside the first bin.
    g0 = lambda x: 1.2 - x

    def alt(x):
        return 1.2 - x + x * (x - 0.3) * (x - 0.7)

    np.testing.assert_allclose(g0(t), alt(t))
    assert abs(quad(lambda x: 1 / alt(x) - 1 / g0(x), 0, 0.3)[0]) > 0.001


def test_recorded_pilot_returns_and_endpoint_filters():
    raw = saved("cut_clock_signs")["probabilities"]
    long = j.long_data()
    for k, (z, e) in long.items():
        normal = j.cc.read(raw, k)[0]
        assert np.max(abs(z[: len(normal)] - normal)) < 2e-14
        assert np.max(e) < 6e-12
    home = theory.theory(3072)
    assert abs(long["AA"][0] - home).max() < 2e-14
    assert abs(long["AB"][0] - long["BA"][0]).max() < 1e-13
    # Independent double sum with the nine integer endpoint weights.
    c = (
        np.array([10103, -25440, -45212, 209760, 438858, 209760, -45212, -25440, 10103])
        / 737280
    )
    d, e = j.measure(home, np.zeros(len(home)), 1000)
    for i, lag in enumerate((300, 400, 700)):
        q = sum(
            c[a] * c[b] * home[lag + a - b].real for a in range(9) for b in range(9)
        )
        assert d[i] == pytest.approx(1 / sqrt(-pi * 1e6 * q), abs=1e-13)
    assert max(abs(d - [0.3, 0.4, 0.7])) < 1e-12
    with pytest.raises(ValueError):
        j.measure(home, np.ones_like(home.real), 1000)


def test_calibrated_records():
    result = saved("joint_time")
    for name, panel in result["panels"].items():
        rec = np.array(
            saved("six_cuts")["panels"][name]["input_words_and_calibration"]
        )[j.MARKS]
        g = 2 * rec[:, 8]
        last = panel["scan"]["1000"]
        s = np.array(last["length"])
        ds = np.array(last["length_error"])
        geo = last["geo"]
        fit = last["rate"]
        assert fit["max_departure"] < 5e-9
        assert abs(np.diff(fit["slope"])[0]) < 1e-10
        assert sqrt(geo["curvature"]) == pytest.approx(fit["global_h"], abs=2e-10)
        assert 0.129 < geo["gap"] < 0.13
        for a in product([-1, 1], repeat=3):
            y = s + ds * np.array(a)
            k = j.chord(y)
            assert geo["band"][0] <= k <= geo["band"][1]
            for b, (lo, hi) in zip(y, geo["duration_bounds"], strict=True):
                assert lo <= 2 * asinh(b * sqrt(k) / 2) / sqrt(k) <= hi
        # The earlier 1024-sweep trigger and the sharper integer stencil
        # have distinct finite errors. Neither is silently overwritten.
        assert abs(panel["original_curvature"] - panel["six_cut_curvature"]) < 1.1e-7
        assert abs(panel["original_curvature"] - geo["curvature"]) > 0.00013
        assert panel["static_control"]["global_h"] == 0
        assert abs(panel["immediate_control"]["geo"]["curvature"] - 1) < 1e-8
        np.testing.assert_allclose(
            geo["durations"][:2],
            np.log(g[:-1] / g[1:]) / fit["global_h"],
            atol=2e-10,
            rtol=0,
        )
        # The aperture settings are unevenly spaced in reconstructed time.
        assert geo["durations"][1] / geo["durations"][0] > 2.98
        assert abs(sum(geo["durations"][:2]) - geo["durations"][2]) < 1e-12
        for n in (320, 640):
            grid = j.grid(j.long_data(), n)
            ans = j.compare(
                grid, panel["words"], panel["word_error"], geo["modular_prediction"]
            )
            for item, check in zip(
                ans["readings"], panel["compared"][str(n)]["readings"], strict=True
            ):
                assert item["grid_bracket"] == check["grid_bracket"]
                assert abs(item["estimate"] - check["estimate"]) < 2e-8
