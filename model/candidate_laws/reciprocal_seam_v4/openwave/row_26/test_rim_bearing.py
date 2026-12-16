"""Held forecasts, complete direction controls and a wrong-side calibration."""

from itertools import product
import json

import numpy as np
import pytest

from . import rim_bearing as b


def close(x, y, tol=1e-12):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def energy(shift):
    # Independent difference of the primitive. No probabilities or delay controller.
    i, g = b.signs.shape(1 / 80, b.N, shift / b.N)
    h = b.N * np.convolve(g, [1, 0, -1]) / 2
    s = b.signs.ORIGIN + np.arange(i[0] - 1, i[-1] + 2) / b.N
    return np.pi * (s @ h**2) / b.N


def test_replay_and_all_five_predictions():
    saved = json.loads(b.OUT.read_bytes())
    current = b.report()
    close(saved["settings"], b.SITES)
    for report in (current, saved):
        close(b.power(report["a"]) * b.R, energy(0), 5e-10)
        for trial, prior in zip(report["trials"], saved["trials"], strict=True):
            obs = trial["b"]
            close(obs["yes"], prior["b"]["yes"], 2e-14)
            close(obs["blank"], prior["b"]["blank"])
            u = b.power(obs)
            x, e = b.infer(u[:4])
            close(x, trial["placement"], 2e-10)
            close(e, energy(trial["shift"]), 5e-10)
            close(x, trial["inferred_centre"])
            close(e, trial["inferred_amplitude"])
            close(b.predict(x, e, obs["blank"]), trial["held"], 2e-14)
            close(trial["held"], obs["yes"][4:], 2e-14)
            d = np.linalg.norm(x)
            overlap = energy(0) * energy(trial["shift"]) / d
            close(overlap, trial["overlap"], 5e-10)
            close(overlap * x / d**2, trial["gradient"], 5e-10)
            close(b.infer(u[:4] / 3)[0], x)
            close(b.infer(2 * np.array(trial["reversed"]) - 1)[0], -x, 2e-10)
        near, far, later = report["trials"]
        close(np.array(near["gradient"]), 4 * np.array(far["gradient"]), 5e-10)
        close(later["overlap"] / far["overlap"], 81 / 80, 5e-10)


def test_full_support_wrong_side_and_unknown_gains():
    for trial in b.report()["trials"]:
        x = np.array(trial["placement"])
        d = np.linalg.norm(x)
        # Even the primitive edges extended by one whole bin and half a step fit.
        margin = (12 + 1.5 + trial["shift"]) / b.N
        assert margin < min(b.R, d - b.R, b.R - b.R**2 / d)
        assert margin < np.linalg.norm(x - b.SITES[8])
        yes, control = trial["b"]["yes"], trial["same_rim_control"]
        close(yes[:8], control[:8], 2e-14)
        assert yes[8] - control[8] > 5.76e-6
        for arm, expected in [(yes, -1), (control, 1)]:
            result = b.branch(arm)
            assert expected * result["value"] > 0.89
            assert result["error"] < 0.042
        # Hiding a random sign flip on any two axes erases this bearing.
        masked = np.mean(
            [b.observe(s * x, trial["shift"])["yes"][:4] for s in b.TETRA * np.sqrt(3)],
            axis=0,
        )
        with pytest.raises(ValueError, match="No resolved bearing"):
            b.infer(2 * masked - 1)


def test_precision_at_all_corners():
    for trial in b.report()["trials"]:
        yes = np.asarray(trial["b"]["yes"][:4])
        limits = b.precision(yes)
        assert limits["angle_deg"] < 0.79
        lo, hi = limits["distance_interval"]
        for signs in product([-1, 1], repeat=4):
            x, _ = b.infer(2 * (yes + b.EPS * np.asarray(signs)) - 1)
            d = np.linalg.norm(x)
            assert lo < d < hi
            assert x @ b.DIRECTION / d > np.cos(np.radians(limits["angle_deg"]))
