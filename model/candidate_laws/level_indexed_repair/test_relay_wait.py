"""Cross-check the transferred clock and its limit on the Level 202 echo."""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

import pytest

HERE = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x"
    / "reversible_command/continuation/lattice/same_clock/peer"
    / "two_returns/mixer/echo/pace"
)
PACE = run_path(str(HERE / "read.py"))


def test_transferred_credits_and_all_matched_flights():
    assert PACE["check"]() == (1356, 382, 248, 384531)


def test_extra_receipt_and_relay_memory():
    gap = run_path(str(HERE / "gap.py"))
    assert gap["check"]() == (1536, 255672)


def test_transfer_to_other_source_and_slow_branch():
    other = run_path(str(HERE / "transfer.py"))
    assert other["check"](timing=False) == {
        "runs": 288, "books": 25248, "slow": 1536, "misses": 4316, "witness": 1,
    }


def test_extra_turns_transfer_and_separate_equal_marks():
    cadence = run_path(str(HERE / "cadence.py"))
    assert cadence["check"](timing=False) == {
        "runs": 64, "X": 2480, "Y": 4896, "active": 3784, "miss": 3592, "witness": 1,
    }


def test_extra_arrivals_are_detected_from_order_alone():
    cadence = run_path(str(HERE / "cadence.py"))
    for pair, first in [(bytes([4, 5]), 1), (bytes([5, 4]), 2)]:
        ordinary = pair * 129
        start, extra, counts = cadence["bursts"](ordinary, [0, 1, 2], 1, 2)
        assert start == first and not extra and cadence["width"](first, counts) == 0
        wrong = pair * 32 + bytes([4]) + pair * 97
        _, extra, counts = cadence["bursts"](wrong, [0, 1, 2], 1, 2)
        assert extra == [33]
        with pytest.raises(AssertionError):
            cadence["width"](first, counts)


def test_a_clock_charging_for_each_issue_cannot_hide_a_third_issue():
    gap = run_path(str(HERE / "gap.py"))
    # Independent example. No receipt 3 in these repeated synthetic intervals.
    bursts = ((0, 1), (0, 1, 2), (1, 2), (1, 2, 0), (2, 0), (2, 0, 1))
    book = b"".join(bytes((4, 5, *s)) for s in bursts) * 27
    assert sum(gap["bound"](book).values()) == 3
    with pytest.raises(AssertionError):
        gap["bound"](bytes((4, 5, 0, 1, 2)) * 160)


def test_duration_bracket_in_the_presence_of_arbitrary_waits():
    rates = run_path(str(HERE / "rates.py"))
    assert rates["check"]() == (64534, Fraction(63, 64), Fraction(65, 64))


def test_missing_calibration_does_not_drop_a_receipt():
    lab = PACE["archive"]("books")[0]
    h = lab["sites"][1]
    reference = lab["runs"]["FS112"]["words"][str(h)]
    table = PACE["scale"](bytes.fromhex(reference))
    marks = PACE["archive"]("late")[0]["runs"]["VSearly"]["marks"][0]
    assert PACE["read_y"](marks, table)[75] == 98
    del table[204]
    with pytest.raises(KeyError):
        PACE["read_y"](marks, table)


def test_unmarked_payments_cannot_date_the_same_receipt():
    for lab in PACE["archive"]("late"):
        y = str(lab["w"])
        first, second = sorted(lab["runs"].values(), key=lambda r: r["marks"][0][74])
        assert first["words"][y] == second["words"][y]
        assert first["marks"][0][74] < second["marks"][0][74]
        assert first["marks"][0][89] > second["marks"][0][89]
