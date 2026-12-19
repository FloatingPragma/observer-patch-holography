"""Control fixtures for the estimator and checks on the archived scores."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import transfer
from ..transit import surveys

# One synthetic detector ring. No synthetic values enter the survey scores.
PAIR = np.array([[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [0, 5]])
B = csr_matrix(np.array([[1, 1, 1, 1, 1, -1]]).T / 3)


def test_exclude_all_moving_endpoints():
    gain = np.zeros((11, 6))
    gain[4, 0] = 1
    mask = transfer.targets(PAIR, gain)
    assert mask.shape == (8, 6)
    assert mask[:2].all() and mask[5:].all()
    np.testing.assert_array_equal(mask[2:5], np.tile([0, 0, 1, 1, 1, 0], (3, 1)))
    # The second move also excludes edge 3 even where smoothing draws
    # a contribution from the first.
    gain[6, 4] = -1
    mask = transfer.targets(PAIR, gain)
    assert not mask[4:7, 3].any()
    w = transfer.weights(mask, np.ones_like(mask))
    assert np.array_equal(w != 0, mask)


def test_smoothing_and_taper():
    signal = np.zeros((12, 2))
    signal[5, 1] = 1
    w = transfer.weights(np.ones_like(signal, bool), signal)
    expected = np.zeros_like(signal)
    expected[1:10, 1] = 512 / 519 * 0.5 ** np.abs(np.arange(-4, 5))
    np.testing.assert_allclose(w, expected)


@pytest.mark.parametrize("mode", ["actual", "absent", "reverse", "early", "late"])
def test_distinct_rotations(mode):
    gain = np.zeros((17, 6))
    gain[6, 0] = 1
    c = np.roll(gain[:, 0], 1)
    d = dict(
        actual=c, absent=0 * c, reverse=-c, early=np.roll(c, -1), late=np.roll(c, 1)
    )[mode]

    def readings(x):
        return np.column_stack(
            (
                3 * np.cos(x / 9),
                3 * np.sin(x / 9),
                2 * np.cos(x / 6),
                -2 * np.sin(x / 6),
            )
        )

    rate = readings(c)[:, None, :]
    impulse = -(readings(d) @ [0, 0.4, 0, -0.6])[:, None] @ B.T
    y = np.vstack([np.zeros(6), np.cumsum((gain + impulse)[:-1], axis=0)])
    result = transfer.score(PAIR, B, gain, dict(rate=rate, lo=y + 2, hi=y - 2))
    assert result["targets"] == 3
    tests = result["tests"]
    assert tests[mode]["sum"] == pytest.approx(0, abs=1e-12)
    assert (abs(tests["actual"]["sum"]) < 1e-12) == (mode == "actual")
    assert tests["effect"]["sum"] == pytest.approx(
        result["weight"] * 1.2 * (np.sin(1 / 9) + np.sin(1 / 6))
    )


def test_repeated_meters():
    # Compute the coefficient of every independent detector scalar by
    # changing just that reading. A shared opening contributes only once.
    gain = np.zeros((7, 6))
    gain[1:4, 0] = [1, -1, 1]
    tape = dict(
        lo=np.zeros_like(gain), hi=np.zeros_like(gain), rate=np.zeros((7, 1, 4))
    )
    tests = transfer.score(PAIR, B, gain, tape)["tests"]
    variance = dict.fromkeys(tests, 0.0)
    for name, values in tape.items():
        for index in np.ndindex(values.shape):
            values[index] = 1
            result = transfer.score(PAIR, B, gain, tape)
            for key, row in result["tests"].items():
                variance[key] += row["sum"] ** 2 * (3 if name == "rate" else 6)
            values[index] = 0
    for key, row in tests.items():
        assert variance[key] == pytest.approx(row["se"] ** 2)
    empty = transfer.score(PAIR, B, 0 * gain, tape)
    assert not empty["targets"]
    assert all(row["z"] is None for row in empty["tests"].values())


def test_archived_contrasts():
    data = json.loads((transfer.HERE / "transfer.json").read_bytes())
    assert (
        data["plan"]
        == transfer.PLAN
        == sha256((transfer.HERE / "TRANSFER_PLAN.md").read_bytes()).hexdigest()
    )
    assert data["critical"] == transfer.CRITICAL
    for (name, row), (key, pin), count in zip(
        data["histories"].items(),
        surveys.ARCHIVES,
        (143728, 30798, 70423, 118222),
        strict=True,
    ):
        assert name in key
        assert (
            row["manifest"] == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        )
        assert row["targets"] == count and row["weight"] > 0
        tests = row["tests"]
        assert tests["absent"]["sum"] - tests["actual"]["sum"] == pytest.approx(
            tests["effect"]["sum"]
        )
        for mode, entry in tests.items():
            if mode != "effect":
                assert entry["se"] ** 2 == pytest.approx(
                    row["var_electric"] + row["var_loop"]
                )
            assert entry["z"] == pytest.approx(entry["sum"] / entry["se"])
            if mode in ("actual", "same"):
                assert abs(entry["z"]) < data["critical"]
            else:
                assert entry["z"] > data["critical"]
