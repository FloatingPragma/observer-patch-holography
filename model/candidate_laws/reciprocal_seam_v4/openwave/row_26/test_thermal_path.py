"""Independent coherent integrals, entropy and signed finite-mode controls."""

import json
from math import exp, log, log1p, pi, sqrt

import numpy as np
import pytest

from . import thermal_path as t


def test_rates_and_entropy():
    now = t.report()
    saved = json.loads(t.OUT.read_bytes())
    raw = json.loads(t.SOURCE.read_bytes())
    for key, value in now.items():
        if key != "arms":
            assert saved[key] == value
    x, w = np.polynomial.hermite.hermgauss(30)
    for row, ref, src in zip(now["arms"], saved["arms"], raw["arms"], strict=True):
        n = row["occupation"]
        power = src["one_mode"]["linear_power"]
        assert row["power"] == pytest.approx(power, rel=1e-11)
        assert row["fraction"] == pytest.approx(0.448596539)
        assert row["radius"] > t.STEP

        def entropy(s):
            k = sqrt((n + 0.5 + 2 * s * power) * (n + 0.5)) - 0.5
            return (1 + k) * log1p(k) - k * log(k)

        assert (entropy(0.01) - entropy(-0.01)) / 0.02 == pytest.approx(
            row["entropy_slope"], rel=1e-8
        )
        for s, p in zip(now["settings"], row["no_click"], strict=True):
            direct = (
                w @ np.exp(-(n + 2 * s * power) * x**2) * (w @ np.exp(-n * x**2)) / pi
            )
            assert p == pytest.approx(direct, abs=1e-12)
        for key, value in row.items():
            if key != "higher_bands":
                assert ref[key] == pytest.approx(value)
        for band, stored in zip(row["higher_bands"], ref["higher_bands"], strict=True):
            assert band == pytest.approx(stored, rel=1e-10, abs=0)
            j = band["start"]
            scale = power / src["one_mode"]["normalization"]
            low = scale * 16 * pi**2 * j * (1 + j * j) * exp(-2 * pi * (j + 1)) / 3
            assert band["power"] > low
        assert row["higher_bands"][-1]["radius"] < 2


def test_joint_tangent_and_positivity():
    rng = np.random.default_rng(31)
    cov = np.diag([0.1, 0.1, 0.2, 0.2])
    waves = rng.normal(size=(3, 4))
    d = waves.T @ np.diag([1, 1, -1]) @ waves
    bound = t.radius(cov, waves)
    for r in (-0.99, 0.99):
        assert np.linalg.eigvalsh(cov + r * bound * d)[0] > 0
    assert min(np.linalg.eigvalsh(cov + r * bound * d)[0] for r in (-1.01, 1.01)) < 0
    # Divide by the common Gaussian characteristic function. Both paths
    # must agree to first order on mixed quadratures, not just occupations.
    for z in rng.normal(size=(10, 4)):
        f, g, h = waves @ z

        def contrast(s):
            a = sqrt(2 * s)
            return (np.cos(a * f) + np.cos(a * g)) / 2 - np.cos(sqrt(s) * h)

        step = 1e-5
        direct = (4 * contrast(step / 2) - contrast(step)) / step
        gaussian = -(z @ d @ z) / 2
        assert direct == pytest.approx(gaussian, rel=1e-7, abs=1e-9)
    assert np.isinf(t.radius(cov, np.zeros((3, 4))))
