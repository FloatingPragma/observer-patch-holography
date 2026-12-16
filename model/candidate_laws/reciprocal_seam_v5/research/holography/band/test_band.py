"""Proof checks and controls for the booked three-component comparison."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam_v5.research.holography.band import (
    acquire,
    readings,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.band import (
    orientation as optic,
)


def test_all_corrected_menus_and_half_turn_maps():
    table, words, _ = optic.calibration()
    count = 0
    for p, word in zip(table, words, strict=True):
        x = optic.signed(p[:, :, 1]) / optic.GAIN
        G = x @ x.T
        assert np.allclose(x.T @ x, 4 * np.eye(3))
        assert np.max(abs(G / 4 - readings.slow_rational().astype(float))) < 1e-7
        assert np.allclose(p[25:, :, 1][:, optic.IMAG], optic.ordered_probabilities(x))
        assert np.allclose(p[1:25, :, 1][:, optic.REAL], optic.real_probabilities(x))
        if np.array_equal(word[word], np.arange(12)) and not np.array_equal(
            word, np.arange(12)
        ):
            count += 1
            optic.report(p, word)
    assert count == 30


def test_unseen_mouth_control():
    table, words, _ = optic.calibration()
    x, r, mapping, used, prediction, dots = optic.decode(table[30])
    assert mapping[1] == 2 and mapping[2] == 1
    assert np.allclose(r @ r, np.eye(3))
    assert np.allclose(dots, prediction)
    # Different raw button on an unused antipodal row. The inferred turn
    # stays fixed, while the held expectation fails.
    i = next(j for j in range(12) if j not in used and dots[j] > 0.5)
    changed = table[30].copy()
    changed[[1 + 2 * i, 2 + 2 * i], :, 0] = changed[[2 + 2 * i, 1 + 2 * i], :, 0]
    x2, r2, _, _, estimate, seen = optic.decode(changed)
    assert np.array_equal(x2, x) and np.array_equal(r2, r)
    assert abs(estimate[i] - seen[i]) > 1
    # Rephrasing both preparations with a global reflection preserves
    # the Gram and changes the order-sensitive detector.
    mirrored = x * np.array([-1, 1, 1])
    assert np.allclose(mirrored @ mirrored.T, x @ x.T)
    assert (
        np.max(
            abs(optic.ordered_probabilities(mirrored) - optic.ordered_probabilities(x))
        )
        > 0.1
    )
    assert np.array_equal(words[30], words[31])


def test_rank_and_null():
    doc = json.loads((acquire.HERE / "counts.json").read_text())
    record = doc["level10"]
    tally = np.array(record["counts"])[0]
    pilot = np.array(record["pilot"])
    cert = readings.rank_certificate(tally, pilot)
    assert cert["held"] == 27725 and cert["pilot"] == 7035
    # Collapse the third signed channel to a constant in the held comparisons.
    tally[1:25, optic.IMAG[2], 2] = pilot[:, 2, 1]
    with pytest.raises(AssertionError):
        readings.rank_certificate(tally, pilot)


def test_replay_and_finite_exclusions():
    result = readings.analyze()
    assert (
        json.dumps(result, indent=2) + "\n"
        == (acquire.HERE / "results.json").read_text()
    )
    for chart, panel in zip(acquire.CHARTS, result["routes"], strict=True):
        assert panel["raw"]["accepted"] == [chart]
        assert panel["corrected"]["accepted"] == [30, 31]
    assert all(slow < r < fast for _, slow, fast, r in result["clock"])


@pytest.mark.skipif(
    "OPH_V5_OBSERVATIONS" not in os.environ,
    reason="requires archived Level 10 material arrays",
)
def test_mounted_counts():
    stored = json.loads((acquire.HERE / "counts.json").read_text())
    assert acquire.receipt(Path(os.environ["OPH_V5_OBSERVATIONS"])) == stored
