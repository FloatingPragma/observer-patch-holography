"""First-close decision, unequal lengths and replay of the Arc band calculation."""

import json

import numpy as np
from scipy.special import ndtr

from . import field


def test_first_close_gaussian():
    k = np.array([0.08, 0.21, 0.35])
    drive = np.array([30.0, -10.0, 2.0])
    wave = field.record_law.rotation(np.sqrt(k))
    columns = np.sqrt([1.5, 1.5, field.S / 4, field.S / 2, 1 / field.S])[
        :, None
    ] * np.eye(5)

    def close(kick, drift):
        x, p, kick_noise, position_noise, imprecision = columns[:, None, :]
        u = np.sqrt(k[:, None])
        mid = p + np.broadcast_to(kick, len(k))[:, None] * x + u * kick_noise
        final = x + np.broadcast_to(drift, len(k))[:, None] * mid + position_noise
        return np.sqrt(k) * drift * drive, u * final + imprecision

    left, a = close(-field.H * k / 2, field.H)
    right, b = close(*wave)
    delta = left - right
    expected = sum(
        ndtr(-np.sum(delta**2) / (2 * np.linalg.norm(delta[:, None] * noise)))
        for noise in (a, b)
    )
    result = field.first_close(k, drive, left, wave)
    np.testing.assert_allclose(result["observed_over_source_mean"], 1)
    np.testing.assert_allclose(10 ** result["log10_sum_error_probabilities"], expected)
    assert field.first_close(k, drive, right, wave)["observed_over_source_mean"] < 0


def test_contrasts_cancel_common_pulse_and_preserve_noise():
    # A basis column for each independent run and time index.
    paths = np.eye(15).reshape(3, 1, 5, 15)
    common = np.arange(5)[None, :, None] * 1000
    left, right = field.contrasts(
        paths[0] + common, (paths[1] + common)[:, :4], (paths[2] + common)[:, :2]
    )
    basis = np.vstack((left[0], right[0]))
    np.testing.assert_allclose(basis @ basis.T, np.eye(6), atol=1e-14)


def test_replay():
    saved = json.loads(field.OUTPUT.read_text())
    bands = json.loads(field.OUTPUT.with_name("bands.json").read_text())
    actual = field.run()
    for row, other in zip(actual["raw"], bands["inputs"], strict=True):
        assert row["receipts"] == other["receipts"]
        if "first_close" in row:
            assert row["first_close"]["log10_sum_error_probabilities"] < -103
            assert row["first_close"]["observed_over_source_mean"] > 0
    for x, y in zip(
        actual["raw"] + [actual["joint_contrasts"]],
        saved["raw"] + [saved["joint_contrasts"]],
        strict=True,
    ):
        assert x["lengths"] == y["lengths"]
        for a, b in zip(x["rows"], y["rows"], strict=True):
            for key in ("passes", "degree", "reports"):
                assert a[key] == b[key]
            for key in ("wave", "frozen"):
                for stat in ("kl", "log_ratio", "tv_upper"):
                    np.testing.assert_allclose(
                        a[key][stat], b[key][stat], atol=1e-8, rtol=1e-7
                    )
