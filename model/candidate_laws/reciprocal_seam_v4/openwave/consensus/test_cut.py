"""Compare the exchange decomposition with a full six-amplitude readout."""

from math import cos, log, pi, sin, sqrt

import numpy as np

from . import cut


def test_stationary():
    for w in (0, 1 / 3, 0.5, 1):
        np.testing.assert_allclose(cut.stationary(w), (1 - w) / 2, atol=1e-13, rtol=0)


def test_cut():
    cut.check_source()
    for charged in (False, True):
        left, right = cut.charts(charged)
        np.testing.assert_allclose(left, right, rtol=0, atol=1e-13)
        np.testing.assert_allclose(left @ left, left, rtol=0, atol=1e-13)
        for t in (-0.1, 0, 0.1):
            record = cut.read(t, charged)
            x = cos(t) / sqrt(2)
            y = sin(t) * np.exp(1j * record["delta"])
            p = abs(x - y) ** 2 / 2
            assert abs(record["odd"] - p) < 1e-14
            np.testing.assert_allclose(
                record["sequence"],
                [[p / 4, 3 * p / 4], [p / 4, 1 - 5 * p / 4]],
                rtol=0,
                atol=1e-14,
            )
            np.testing.assert_allclose(
                record["sharp"], cut.read(-t, charged)["sharp"], rtol=0, atol=1e-14
            )
            price = cut.CHI * (1 if charged else 5) + 2 * cut.RATE * p
            np.testing.assert_allclose(record["cost"], price, rtol=0, atol=1e-14)
            # Two marker colours. Apply the B sign rotation on the two
            # participating addresses and use either colour basis at the tip.
            amp = np.outer([x, y, x], np.ones(2) / sqrt(2))
            u = np.array([[1, -1, 0], [1, 1, 0], [0, 0, sqrt(2)]]) / sqrt(2)
            det = u @ amp
            signals = np.sum(abs(det[:2]) ** 2, axis=1)
            np.testing.assert_allclose(
                np.r_[signals, abs(det[2]) ** 2], record["joint"], rtol=0, atol=1e-14
            )
            c, s = cos(pi / 12), sin(pi / 12)
            v = np.array([[c, s], [-s, c]])
            np.testing.assert_allclose(
                abs(v @ det[2]) ** 2, x * x * np.array([0.75, 0.25]), rtol=0, atol=1e-14
            )
            np.testing.assert_allclose(v.T @ v @ det[2], det[2], rtol=0, atol=1e-14)
        ref = cut.read(0, charged)
        np.testing.assert_allclose(ref["joint"], [0.25] * 4, rtol=0, atol=1e-14)
        eps = 1e-5
        a, b = cut.read(-eps, charged), cut.read(eps, charged)
        for key in ("tip_entropy", "full_entropy", "sign_bound", "tip_bound"):
            assert abs(a[key] - b[key]) / (2 * eps) < 1e-8
        slope = (b["sign_entropy"] - a["sign_entropy"]) / (2 * eps)
        assert abs(slope + cos(ref["delta"]) * log(3) / sqrt(2)) < 1e-8
