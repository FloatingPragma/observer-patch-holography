"""Two readings cannot distinguish a relabelled channel from eight copies."""

import json
from pathlib import Path

import numpy as np
import pytest

from .colour_sky import contractions, cubic, experiment, report


def test_saved_and_control():
    actual = report()
    stored = json.loads(Path(__file__).with_name("colour_sky.json").read_text())
    for key in ("seam", "quadratic_curl"):
        for a, b in zip(actual[key], stored[key], strict=True):
            assert a == pytest.approx(b, abs=1e-10)
    last = actual["seam"][-1]
    assert last["windows"] == 1152
    assert last["off_diagonal_max"] < 1e-8
    assert last["variance_per_channel"] == pytest.approx(1 / np.pi**2, abs=2e-5)
    assert last["pair"] == pytest.approx(last["same_windows_pair"], abs=1e-10)
    assert last["triple"] == pytest.approx(1 / 20736, abs=1e-8)
    assert last["same_windows_triple"] / last["triple"] == pytest.approx(
        np.sqrt(8), abs=1e-7
    )
    assert last == pytest.approx(experiment(1 / 128, 16, bins=8192), abs=1e-10)
    assert last["off_diagonal_max"] < actual["seam"][0]["off_diagonal_max"] / 100


def test_curl_quadrature_and_rotation():
    data = cubic(32, 128)
    assert data == pytest.approx(cubic(32), abs=2e-9)
    assert data["triple"] == pytest.approx(1 / 20736, abs=3e-7)
    assert data["pair"] == pytest.approx(1 / 256, abs=2e-5)
    rng = np.random.default_rng(462)
    r = np.linalg.qr(rng.uniform(size=(8, 8)))[0]
    mats = [np.eye(8, dtype=complex) * c for c in [1, 1 / 16, 1 / 81]]
    assert contractions(*[r @ m @ r.T for m in mats]) == pytest.approx(
        (1 / 256, 1 / 20736)
    )
    # Incorrect delay calibration changes the same readings.
    shifted = [np.eye(8, dtype=complex) * c for c in [1, 1 / 81, 1 / 625]]
    assert contractions(*shifted)[1] < 1e-6
    with pytest.raises(ValueError):
        experiment(1 / 128, 16, bins=128)
