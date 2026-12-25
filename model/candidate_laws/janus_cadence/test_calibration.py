"""Exhaust the local decoding possibilities and replay both full screens."""

from itertools import product
import json

import pytest

from . import calibration, trial


@pytest.mark.parametrize("level", [0, 1])
def test_local_star(level):
    near = trial.neighbours(level)
    labels = calibration.labels(near)
    for h, row in enumerate(near):
        a, b, c = [labels[h] ^ labels[j] for j in row]
        assert {a, b, c, a ^ b, b ^ c, a ^ c, a ^ b ^ c} == set(range(1, 8))
        for costs in product((1, 2), repeat=3):
            word = labels[h]
            for j, p in zip(row, costs, strict=True):
                if p == 1:
                    word ^= labels[h] ^ labels[j]
            samples = [
                (labels[h] >> i & 1, tuple(labels[j] >> i & 1 for j in row), word >> i & 1)
                for i in range(3)
            ]
            assert calibration.read(samples) == costs
            with pytest.raises(ValueError):
                calibration.read(samples[:2])


@pytest.mark.parametrize("level", [0, 1])
def test_calibrated_replies(level):
    result = calibration.collect(level)
    assert result == json.loads(calibration.RECORD.read_text(encoding="utf-8"))[level]
    scores = result["scores"]
    assert scores["identified"] + scores.get("censored", 0) == 16
    assert scores["immediate_errors"] > 0
    assert scores["costs"] == 16 * 3 * len(trial.neighbours(level))
    if level:
        assert scores["identified"] == 16
    else:
        assert scores["censored"] > 0


def test_earlier_waits():
    repeat = json.loads(calibration.RECORD.read_text(encoding="utf-8"))[1]["repeat"]
    assert calibration.retrospective(repeat) == 32
