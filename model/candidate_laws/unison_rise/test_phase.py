"""Independent detector checks and replay of the released private signs."""

from itertools import product
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np
import pytest

from . import phase


def test_reset_negative_rotation_and_missing_reads():
    # Free increments pi/2, pi/2, 0. Odd home reads -Y and resets at 1.
    counts = np.full((3, 2, 4), 128)
    counts[:2, :, 1] = 256
    counts[2, :, 0] = 256
    signs = np.array([[0, -1], [-1, 0], [1, -1]])
    result = phase.check(signs, counts, 0.06)
    assert result["long"]["reads"] == 2 and result["all"]["reads"] == 4
    assert result["all"]["free"]["brier"] < 2e-18
    assert result["long"]["free"]["brier"] < 2e-18
    assert phase.check(-signs, counts, 0.06)["long"]["free"]["brier"] > 0.99
    assert phase.check(0 * signs, counts, 0.06)["long"] == dict(reads=0)


def test_saturated_and_unresolved_do_not_erase_signs():
    counts = np.array([[[128, 128, 128, 256]], [[128, 256, 192, 128]]])
    signs = np.array([[0], [-1]])
    row = phase.check(signs, counts, 0.06)
    assert row["invalid_ages"] == dict(free=[1], biased=[1])
    for name in ("free", "biased"):
        assert row["long"][name]["abstained"] == 1
        assert row["long"][name]["brier"] == 0.25
    counts[0, 0, 0] = 257
    with pytest.raises(ValueError):
        phase.check(signs, counts, 0.06)


def test_static_envelope_for_all_short_histories():
    # A static reset source with arbitrary probabilities in two strata.
    gap = np.array([1, 1, 2, 2, 2])
    axis = np.array([0, 0, 1, 1, 1])
    null = np.array([0.4, 0.4, 0.7, 0.7, 0.7])
    alternative = np.array([0.1, 0.9, 0.2, 0.7, 0.95])
    expectation = 0.0
    for signs in product((False, True), repeat=len(gap)):
        yes = np.array(signs)
        p = np.prod(np.where(yes, null, 1 - null))
        q = np.prod(np.where(yes, alternative, 1 - alternative))
        upper = exp(phase._static(gap, axis, yes))
        assert p <= upper + 1e-15
        expectation += p * q / upper
    assert expectation <= 1


def replay(name):
    folder = Path(__file__).parent / "records" / name
    with np.load(folder / "lab.npz", allow_pickle=False) as f:
        lab = f["lab"]
        tick = np.flatnonzero(lab[:, 0, 0] == 1)
        assert np.all(np.diff(tick) == 1) and np.all(lab[tick, :, 0] == 1)
        du = sqrt(1.5) / (3 * sqrt(lab.shape[1] * sqrt(3) / (16 * pi)))
        return phase.check(f["hand"][tick], lab[tick, :, 1:5], du)


def test_actual_signs_and_controls():
    rise = replay("rise")
    row = rise["long"]
    assert row["reads"] == 3949 and rise["all"]["reads"] == 8206
    assert rise["saturated_home_settings"] == [35, 1281, 0, 0]
    assert rise["invalid_ages"] == dict(free=[], biased=[])
    assert row["free"]["log10_p_upper"] < -129.95
    assert row["biased"]["log10_p_upper"] < -129.95
    assert (
        row["free"]["brier"]
        < 0.13
        < row["constant"]["brier"]
        < row["reversed"]["brier"]
    )
    for name in ("equilibrium", "frozen"):
        assert replay(name)["long"]["free"]["log10_p_upper"] == 0.0
    detuned = replay("detuned")["long"]
    assert detuned["free"]["log_likelihood"] - detuned["biased"]["log_likelihood"] > 270
    for name in ("early", "late"):
        assert replay(name)["long"]["free"]["log10_p_upper"] < -11
