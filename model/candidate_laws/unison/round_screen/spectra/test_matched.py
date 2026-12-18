"""Observable calibration integrity and reproduction of the original decisions."""
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen.spectra import matched, packet


def test_held_sphere_cannot_change_external_fit():
    rng = np.random.default_rng(74)
    labels = np.repeat([0, 1, 2], 6)
    scores = {k: rng.normal(size=(144, len(labels))) for k in range(4)}
    fit = matched.reference(scores, labels, 0)
    scores[0][:] += 100
    scores[1][96:] -= 100
    np.testing.assert_array_equal(fit, matched.reference(scores, labels, 0))
    scores[2][:32] += 1.0
    alt = matched.reference(scores, labels, 0)
    np.testing.assert_array_equal(fit[1:], alt[1:])
    np.testing.assert_allclose(alt[0, :, 0] - fit[0, :, 0], 1.0 / 3)
    scores[1] = scores[1][:95]
    with pytest.raises(ValueError, match="96 active"):
        matched.reference(scores, labels, 0)


def test_geometry_only_control_and_extrapolation():
    rng = np.random.default_rng(91)
    labels = np.repeat([0, 1], [12, 24])
    x = rng.normal(size=(128, len(labels)))
    z = matched.correct(x, labels)
    for c in range(2):
        np.testing.assert_allclose(z[:, labels == c].mean(axis=1), 0, atol=1e-13)
        np.testing.assert_allclose(z[:, labels == c].std(axis=1), 1)
    np.testing.assert_allclose(z, matched.correct(x * (labels + 1) + labels * 4, labels),
                               atol=1e-13)
    # The final calibration is frozen after age 96, with no held-time updates.
    fit = np.ones((3, 2, 2))
    fit[:, :, 0] = np.arange(3)[:, None]
    corrected = matched.correct(x, labels, fit)
    np.testing.assert_allclose(corrected[64:], x[64:] - 2)
    with pytest.raises(ValueError, match="spread"):
        matched.correct(np.ones_like(x), labels)


def test_external_calibration_removes_common_class_bias():
    rng = np.random.default_rng(510)
    labels = np.repeat(np.arange(4), [12, 30, 60, 120])
    scores = {i: rng.normal(size=(128, len(labels))) for i in range(4)}
    changed = {i: v * (labels + 1) + 4 * labels for i, v in scores.items()}
    def held(data):
        return matched.correct(data[0], labels, matched.reference(data, labels, 0))
    baseline = held(scores)
    np.testing.assert_allclose(held(changed), baseline, atol=1e-13)
    changed[0][64, 0] += 2
    assert held(changed)[64, 0] > baseline[64, 0]


def test_original_decisions_and_full_reporting():
    raw = json.loads(Path(packet.__file__).with_suffix(".json").read_text())
    result = json.loads(Path(matched.__file__).with_suffix(".json").read_text())
    assert sum(result["class_sizes"]) == 642
    for tr, original in zip(result["trials"], raw["trials"], strict=True):
        assert tr["receipts"] == original["receipts"]
        assert tr["original"] == original["windows"]
        for variant in ("external", "concurrent"):
            assert [r["opening"] for r in tr[variant]] == [r["opening"] for r in tr["original"]]
    for key, summary in result["summary"].items():
        windows = [w for t in result["trials"] for w in t[key]]
        assert summary["all"]["windows"] == len(windows) == 26
        assert summary["through_96"]["windows"] == 12
        assert summary["after_96"]["windows"] == 14
        assert summary["all"]["passed"] == sum(all(r["gates"].values()) for r in windows)
