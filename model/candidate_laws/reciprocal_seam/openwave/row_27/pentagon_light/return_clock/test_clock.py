"""Finite oscillator amplitudes, phase wraps and detector controls."""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.return_clock.path import (
    amplitude,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.return_clock.readout import (
    WINDOW,
    extract,
    intervals,
    N,
)


def test_fock_path_interference():
    # Independent oscillator Hilbert space for a calibrated one-mode control.
    size = 28
    vac = np.eye(size)[:, 0]
    lower = np.diag(np.sqrt(np.arange(1, size)), k=1)
    x = lower.T - lower
    d = 0.31
    g = 0.17
    phi = 0.096
    modes = SimpleNamespace(theta=np.array([0.72]))
    data = (np.array([g]), np.array([d]), phi)
    for spacing, sign in ((1, 1), (1, -1), (2, -1)):
        expected = amplitude(11, spacing, sign, modes, data)
        drift = np.diag(np.exp(-1j * spacing * 0.72 * np.arange(size)))
        for col, arm in enumerate((0, 1, -1)):
            p = expm(d * x) @ vac
            y = vac
            for n in range(11):
                z = np.vdot(expm(-d * x) @ p, y) * np.exp(1j * n * spacing * phi)
                assert abs(z - expected[n, col]) < 2e-12
                p = drift @ p
                y = drift @ expm(arm * sign**n * g * x) @ y


def test_offset_and_reversal():
    rng = np.random.default_rng(17)
    modes = SimpleNamespace(theta=np.linspace(0.05, 1, 28))
    kick = rng.normal(size=28) / 10
    offset = rng.normal(size=28) / 10
    for spacing in (1, 2):

        def phase(d, phi):
            return extract(amplitude(N, spacing, -1, modes, (kick, d, phi)))

        predicted = phase(offset, 0.8)
        clear = phase(np.zeros_like(offset), 0)
        np.testing.assert_allclose(predicted, clear, rtol=0, atol=1e-12)
        delta = np.pi + spacing * modes.theta
        n = np.arange(N)[:, None]
        direct = (n * np.sin(delta) - np.sin(n * delta)) / (2 * (1 - np.cos(delta)))
        np.testing.assert_allclose(clear, direct @ (kick * kick), rtol=0, atol=1e-12)


def test_window_at_band_edge():
    delta = np.linspace(np.pi, 5 * np.pi / 3, 501)
    h = np.exp(1j * delta[:, None] * np.arange(len(WINDOW))) @ WINDOW
    assert max(abs(h)) <= 3**-16 + 1e-13
    assert len(WINDOW) == 81 and abs(WINDOW.sum() - 1) < 1e-12


def test_held_clock_comparison():
    rec = json.loads(Path(__file__).with_name("readings.json").read_text())
    assert rec["settings"] == 20712
    r = rec["comparison"]["gradient"]
    assert r[1]["outer_over_inner"][1] < r[0]["outer_over_inner"][0] < 1
    assert r[3]["outer_over_inner"][1] < 1
    assert r[0]["predicted"] == r[2]["predicted"]
    for v in rec["marked"]:
        assert v["raw_change"] > 0.05
        item = next(
            x
            for x in rec["faces"][str(v["face"])]["readings"]
            if x["spacing"] == v["spacing"] and x["sign"] == -1 and x["tag"] == -3
        )
        value, radius = intervals(np.asarray([v["counts"]]))
        assert abs(np.sin(value[0] - item["predicted_echo"])) < radius[0]
        assert v["marked_echo"][0] <= item["predicted_echo"] <= v["marked_echo"][1]
