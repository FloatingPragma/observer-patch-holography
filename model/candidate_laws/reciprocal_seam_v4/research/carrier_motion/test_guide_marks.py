"""Independent calibration, directed lags and tests of the four-mark forecast."""

import json

import numpy as np
from scipy.linalg import eigh, toeplitz

from ...openwave.row_28 import guide_current as guide
from . import guide_marks as g
from .test_motion import saved


def records():
    return json.loads(g.c.INPUT.read_bytes())["probabilities"]


def test_fixed_clock_and_remote_controls():
    raw = g.make()
    expected = saved("guide_marks")
    assert raw["source_sha256"] == expected["source_sha256"]
    assert raw["manifest_sha256"] == expected["manifest_sha256"]
    for key, row in raw["windows"].items():
        ref = expected["windows"][key]
        for size in (
            "minimum_real",
            "gap",
            "max_flow_error",
            "relative_input",
            "least_gain",
        ):
            np.testing.assert_allclose(row[size], ref[size], rtol=1e-7)
        assert row["least_gain"] > 0.05
        assert row["max_flow_error"] < 2.1e-6
        for mode in ("sharp", "smooth"):
            for test, saved_test in zip(row[mode], ref[mode], strict=True):
                for k, v in test.items():
                    np.testing.assert_allclose(v, saved_test[k], rtol=1e-6, atol=1e-6)
                assert test["constant_margin"] > 0.0025
                assert test["half_line_margin"] > 0.16
                assert test["reverse_first_step"] < -21
                assert max(test["error"]) < 0.0075
                if mode == "sharp":
                    assert min(abs(x) for x in test["residual_interval"]) > 1.08
                    assert np.prod(test["residual_interval"]) > 0
                    assert test["max_vs_matched_aperture"] < 0.019


def test_second_reading_from_independent_home_spectrum():
    # Home weights from the exact turn, with ordinary rather than
    # generalized eigensolver. Independently contract the two remote pilots.
    data = records()
    lag = guide.theory(770)

    def remote(key):
        a, b = np.moveaxis(2 * np.array([q[key] for q in data]) - 1, -1, 0)
        return np.prod(((a + 1j * b) * guide.PILOTS).sum(axis=1), axis=1).imag

    ab, ba = remote("AB"), remote("BA")
    for n in (320, 640):
        C = toeplitz(lag[:n])
        w, V = eigh(C.real)
        root = (V * np.sqrt(w)) @ V.T
        inv = (V / np.sqrt(w)) @ V.T
        eigen, U = eigh(1j * (inv @ C.imag @ inv))
        coord = (np.arange(n) + 0.5) / n
        f = coord * (1 - coord)
        a = U.conj().T @ root @ np.column_stack([f, coord * f])
        forecasts = saved("guide_marks")["windows"][str(n)]["sharp"]

        # Cumulative readings via prefix sums on each side of lag zero.
        def total(d, ab=ab, ba=ba):
            return np.where(
                d > 0,
                np.cumsum(ab)[np.maximum(d - 1, 0)],
                np.cumsum(ba)[np.maximum(-d, 0)],
            )

        idx = np.arange(n)
        weights = np.stack(
            [total(i - idx) - total(-128 - idx) for i in (n // 4, n // 2, 3 * n // 4)]
        )
        for j in range(4):
            phase = np.exp(1j * j * g.STEP * np.log((1 - eigen) / (1 + eigen)))
            signal = weights @ inv @ U @ (phase[:, None] * a)
            t = n * (signal[:, 1] / signal[:, 0] - 1)
            assert max(abs(t - [p["optical_labels"][j] for p in forecasts])) < 2e-6


def test_exact_change_of_reading_and_positive_energy():
    # Zero extension energy and first difference of the measured current.
    lag = guide.theory(770)
    for n in (20, 57, 132):
        x = np.arange(n, dtype=float) ** 2
        C = toeplitz(lag[:n])
        direct = x @ C.real @ x
        internal = -0.5 * np.sum(C.real * (x[:, None] - x[None, :]) ** 2)
        # The infinite real sum vanishes. The two missing tails follow
        # from the partial row sum, including the diagonal once.
        boundary = np.cumsum(lag.real[:n]) - 0.5
        exterior = x**2 @ (boundary + boundary[::-1])
        assert abs((internal + exterior) / direct - 1) < 1e-12
        np.testing.assert_allclose(
            C.imag @ x, 0.5 * (np.r_[x[1:], 0] - np.r_[0, x[:-1]])
        )
        assert np.min(np.linalg.eigvalsh(C)) > 0
