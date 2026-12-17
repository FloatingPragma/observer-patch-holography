"""Independent frequency-vector construction without folding lags or using FFT."""

import json
from math import factorial
from pathlib import Path

import numpy as np
import pytest

from .curvature_history import experiment, predict, setup, windows


def test_tiny_cross_window_readout():
    args = (1 / 32, 1.5, 2, 256, 8, 2)
    order = 6
    x = 0.25
    coeff, u, k, w = setup(*args)
    width = len(coeff)
    # Work with explicit spectral amplitudes of every single window.
    shifts = args[1] * np.arange(2 * width).reshape(2, width)
    base = coeff[None, :, None] * np.sqrt(w) * np.exp(-1j * shifts[:, :, None] * k)
    ik = 1j * u[:, None] * k

    def tensor(a, b):
        return np.sqrt(2) * np.einsum("ai,aj->ij", a, b)

    def direct(r):
        a = np.sum(base * np.exp(ik * r), axis=1)
        return tensor(a, a)

    single = [np.sum(base * (ik**i / factorial(i)), axis=1) for i in range(order)]
    jets = [
        sum(tensor(single[j], single[i - j]) for j in range(i + 1)).ravel()
        for i in range(order)
    ]
    explicit = np.conj(jets) @ np.transpose(jets)
    gram, held, r = windows(*args, order, x)
    np.testing.assert_allclose(gram, explicit / explicit[0, 0], rtol=2e-11, atol=5e-12)
    assert held == pytest.approx(
        np.vdot(direct(-x), direct(x)) / explicit[0, 0], abs=1e-12
    )
    for sign in (-1, 1):
        approx = sum((sign * x) ** i * v for i, v in enumerate(jets))
        assert (
            np.linalg.norm(approx - direct(sign * x).ravel()) / np.linalg.norm(jets[0])
            <= r
        )
    # The withheld setting cannot alter any of the input Gram entries.
    moved, held2, _ = windows(*args, order, 2 * x)
    np.testing.assert_array_equal(gram, moved)
    assert held2 == pytest.approx(
        np.vdot(direct(-2 * x), direct(2 * x)) / explicit[0, 0], abs=1e-12, rel=0
    )
    assert abs(held2 - held) > 2e-12
    assert predict(gram, 0) == pytest.approx(1)


def test_saved_runs_and_changed_delay():
    runs = json.loads(Path(__file__).with_name("curvature_history.json").read_text())[
        "runs"
    ]
    for row in runs:
        settings = {
            name: row[name] for name in ("spacing", "delay", "order", "bins", "cutoff")
        }
        actual = experiment(**settings)
        assert actual == pytest.approx(row, abs=2e-11, rel=1e-9)
        assert (
            actual["absolute_difference"]
            < actual["quadrature_taylor_bound_before_roundoff"]
            < 2e-6
        )
    assert abs(runs[-1]["direct_real"] - 256 / 625) < 1.2e-5
    assert runs[0]["direct_real"] < runs[1]["direct_real"] < runs[2]["direct_real"]
    # Vary frequency mesh without changing the incoming face step or half-shift.
    refined = experiment(delay=4, spacing=1 / 64, order=4, bins=4096)
    assert refined["direct_real"] == pytest.approx(
        runs[0]["direct_real"], abs=1e-10, rel=0
    )


def test_invalid_resolution():
    for kw in ({"bins": 32}, {"degree": 0}, {"spacing": 1.0}):
        with pytest.raises(ValueError):
            experiment(**kw)
