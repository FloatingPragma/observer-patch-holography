import copy

import numpy as np
import pytest

from .check import evaluate
from .reader import infer, panel, returns
from .source import read


def test_predictions():
    result = evaluate()
    old = read("result.json")
    assert result["unique_after_seven"] == 19
    assert result["survivors_after_six"] == {"1": 2, "2": 16, "3": 1}
    for field in ("archive", "development", "fresh", "held.json", "seal.json"):
        assert result[field] == old[field]
    assert result["native_max_error"] < 1e-12
    for section, count in (("development", 180), ("fresh", 960)):
        for k in ("colour", "charged"):
            scores = result[section]
            assert scores[k + "_direct_misses"] == 0
            assert scores[k + "_erase_misses"] == count
            assert scores[k + "_opposite_misses"] == (0 if k == "colour" else count)


def test_cone():
    reg = read("local.json")["registration"]
    fields = np.random.default_rng(20261217).integers(-4, 5, (100, 16))
    for h in range(2):
        p = panel(reg, h)
        for stop in range(1, 9):
            trimmed = fields.copy()
            trimmed[:, [k for k, t in p[-1].items() if t >= stop]] = 0
            for j in (3, 4):
                assert (
                    np.max(
                        abs(returns(p, fields, j, stop) - returns(p, trimmed, j, stop))
                    )
                    < 1e-12
                )


def test_no_forced_classification():
    data = read("local.json")
    bad = copy.deepcopy(data["counts"]["matched"])
    bad[0][0][0] = 0
    with pytest.raises(ValueError, match="incompatible"):
        infer(data["registration"], bad)
