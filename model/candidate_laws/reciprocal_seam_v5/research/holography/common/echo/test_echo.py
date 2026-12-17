import pytest

from .acquire import setup
from .check import evaluate, read
from .solve import solve


def test_echo_forecast():
    result = evaluate()
    assert result == read("result.json")
    assert result["survey"] == {"registered_paths": 678, "shortest": 264}
    for panel in result["comparisons"].values():
        for tag in ("prior", "joint", "marked", "unmarked", "later", "colour_flip"):
            assert panel[tag + "_misses"] == 0
        assert panel["charged_flip_misses"] == 750
        assert panel["erased_misses"] == 900


def test_inconsistent_profiles():
    reg, _ = setup()
    bank = read("train.json")["cohorts"]
    with pytest.raises(ValueError, match="incompatible overlapping"):
        solve(reg, [bank["matched"][0], bank["reversed"][1]])
