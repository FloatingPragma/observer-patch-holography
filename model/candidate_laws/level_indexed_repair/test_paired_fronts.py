"""Verify the frozen level-indexed pulse, motion and interval comparisons."""

from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

import pytest

HERE = Path(__file__).resolve().parent / "experiments" / "paired_fronts"
C = runpy.run_path(str(HERE / "coincidence.py"))
A = runpy.run_path(str(HERE / "rate.py"))
S = runpy.run_path(str(HERE / "separation.py"))
P = runpy.run_path(str(HERE / "paths.py"))
T = C["T"]
M = T["M"]
R = M["R"]


@pytest.mark.parametrize("key", R["CASES"])
def test_openings(key):
    result = P["check"](key, key in ("3", "202", "thin"))
    if key == "thin":
        assert result == {"agree": 10683, "different": 11817}
        assert R["check"](key)[0] == {
            "chart": 7, "located": 14, "beacon": 5, "target": 1117, "completed": 2323}
    else:
        assert result == {"agree": 22500}


def test_blind_control():
    control = S["B"]["check"]("thin")
    assert (control["accepted"], control["located"], control["inside"]) == (2, 0, 2)


@pytest.mark.parametrize("key", ("3", "202"))
def test_separation_and_motion(key):
    S["B"]["check"](key)
    _, table = S["B"]["measurement_table"](key)
    assert S["profiles"](table) == {
        "ball": 28, "column": 12, "diagonal": 7, "aligned": 103, "exact": 5253,
        "under": 1710, "false_one": 399}
    counts, paths = M["check"](key)
    assert counts["predicted"] == 210 and counts["absorbed"] == 35
    assert (counts["initial"], counts["continuous", 3*2]) == (12, 0)
    assert (counts["nonlinear"], counts["simultaneous"], counts["block"], counts["old"]) == (
        (14, 9, 2046, 1780) if key == "3" else (15, 10, 2044, 1740))
    aligned = S["moving"](R["calibrate"](R["load"](key)), paths)
    assert (aligned["aligned", 3], aligned["fixed", 3], aligned["varied"]) == (
        (3, 1, 3) if key == "3" else (4, 0, 2))


@pytest.mark.parametrize("key", ("3", "202"))
def test_clocks(key):
    triples, blocks = T["check"](key)
    assert (triples["wrong"], blocks["wrong"], blocks["corrected"], blocks["held"]) == (
        (404, 4, 80, 665) if key == "3" else (459, 2, 146, 656))
    result = A["check"](key)
    for seed, unique, old in ((1477, 2, 2051), (2411, 27, 2040)) if key == "3" else (
            (1477, 7, 2051), (2411, 14, 2044)):
        row = result[seed, True]
        assert row["intended"] == row["unit"] == row["tests"] == 2052
        assert row["triple"] == 684 and row["hit"] == 4104
        assert row["fractional"] == unique
        assert result[seed, False]["unit"] == old


def test_identification():
    for errors in product((0, 1), repeat=3):
        dates = [2*i+e for i, e in enumerate(errors)]
        assert {a for a, _ in A["inverse"]([17+3*t for t in dates])} == {3}
        lo, hi = A["fractional"](dates)
        assert lo <= 1 <= hi
        assert (lo == hi) == (errors[0] == errors[2] != errors[1])
    assert A["fractional"]((2, 4, 6)) == (Fraction(3, 4), Fraction(5, 4))
    assert A["inverse"]((1, 2, 9)) == set()
    assert A["inverse"]((None, 2, 5)) == set()
    assert C["check"]() == {"separated": 9, (1, 3): 4, (1, 2): 2, (1, 1): 1, (0, 1): 2}
    with pytest.raises(AssertionError):
        C["pins"]((1, 2, 2, 3), (3, 4, 7, 7))
    with pytest.raises(AssertionError):
        C["pins"]((1, 1, 2, 3), (3, 3, 7, 7))


def test_changed_payer_word_is_rejected():
    roster = {"0": [[], [1]], "1": [[0], []]}
    assert C["receipts"](0, {0: "1b63", 1: "1860"}, roster) == (1, 1, 2, 2)
    with pytest.raises(AssertionError):
        C["receipts"](0, {0: "1b63", 1: "1060"}, roster)
