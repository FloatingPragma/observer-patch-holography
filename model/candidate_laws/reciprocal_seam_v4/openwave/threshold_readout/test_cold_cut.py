"""Check the finite estimator, its gap bound, and the short-window failure."""

import json
from math import atanh, cosh
from pathlib import Path

import numpy as np

from . import cold_cut as c


RAW = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    c.verify(c.read(), RAW)


def test_trace_weights_and_extremal_taper():
    for n in (1, 2, 5, 12):
        d = 0.4
        z = np.exp(2j * np.pi * np.arange(n + 1) / (n + 1))
        a = np.array([[[1, d / 2], [y * d / 2, y]] for y in z])
        value = np.trace(np.linalg.matrix_power(a, n), axis1=1, axis2=2)
        weights = np.fft.fft(value / value[0]) / (n + 1)
        assert max(abs(weights.imag)) < 1e-13 and min(weights.real) > 0
        assert abs(weights @ np.arange(n + 1) - n / 2) < 1e-13
        np.testing.assert_allclose(
            c.window(z[1:], d, n), value[1:] / value[0], atol=1e-12
        )
        # The alternating extrema reach the same magnitude.
        x = np.sqrt(1 - d**2 / 4) * np.cos(np.arange(n + 1) * np.pi / n)
        theta = np.arccos(x)
        y = np.exp(2j * theta)
        a = np.array([[[1, d / 2], [t * d / 2, t]] for t in y])
        curve = np.trace(np.linalg.matrix_power(a, n), axis1=1, axis2=2) / value[0]
        np.testing.assert_allclose(
            curve * np.exp(-1j * n * theta),
            (-1.0) ** np.arange(n + 1) / cosh(n * atanh(d / 2)),
            atol=1e-12,
        )


def test_budget_and_signed_gap():
    src = json.loads(Path(c.h.__file__).with_suffix(".json").read_bytes())
    for name, count, err, held in (
        ("N", 0, 1e-11, -0.23831518),
        ("P", 2, 5e-14, -0.21061523),
    ):
        panel = RAW[name]
        d = panel["chord_millionths"] / 1e6
        n = panel["max_lag"]
        tail = 324 / d / cosh(n * atanh(d / 2))
        assert tail < 3e-8
        assert 1 / cosh(5 * atanh(d / 2)) > 0.9999
        bounds = np.array(panel["filtered"]) / RAW["eigen_unit"]
        assert min(abs(bounds.ravel())) - 0.5 / RAW["eigen_unit"] > 2 * (
            tail + 8 * 24 * (1 + n / 2) * err
        )
        assert ((bounds < 0).sum(axis=1) == [count, count + 1]).all()
        assert np.min(panel["five"]) > 0.02 * RAW["eigen_unit"]
        assert np.max(abs(np.array(src[name]["side_spectra"]) - panel["filtered"])) <= 1
        impulse = np.array(panel["impulse"]) / RAW["mean_unit"]
        assert abs((impulse[:9] - impulse[9:]) @ c.pulse.W - held) < 5e-9
