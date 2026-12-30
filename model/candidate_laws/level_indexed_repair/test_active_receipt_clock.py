"""One timing calibration must survive every enrolled book at the registered slots."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = (Path(__file__).parent / "experiments/collective_current/phase_transport"
        / "radiated_phase/crest_clocks/third/on_ticket/outside/arms")
ACTIVE = run_path(str(HERE / "active.py"))


def test_active_resolution_and_ordinary_limits():
    run_path(str(HERE / "intake.py"))["check"]()
    ACTIVE["CLOCK"]["certify"]()
    # Increasing the one-issue price to 34 makes this allocation fail.
    trial = ACTIVE["CLOCK"]["witness"]
    with pytest.raises(ValueError):
        trial(24, 1, 34, 43, 3, 34, 1, replies=True)


def test_all_held_arrivals():
    ACTIVE["main"]()
    ACTIVE["check_load"]()


def test_moved_receipt_preserves_counts_but_breaks_the_prediction():
    row = ACTIVE["READER"]["load"](HERE / "active.json.gz")["mixed"]
    word = bytearray.fromhex(row["1945"])
    # Reply to 402. Swap a receipt and an issue without changing either payment count.
    i = 7+4
    assert word[i] >= 3 and word[i+1] < 3
    word[i], word[i+1] = word[i+1], word[i]
    row["1945"] = word.hex()
    _, pairs = ACTIVE["READER"]["signed"](row, False)
    assert len(pairs) == 171030
    with pytest.raises(AssertionError):
        ACTIVE["verify"](row, ACTIVE["MIXED"], next(ACTIVE["calibration"]()))


def test_opposite_nestings_on_the_free_grant():
    free = (Path(__file__).parent / "experiments/source_cone_geometry/free_release"
            / "ow26_closure/enclosed_current/free_path/nested_clocks")
    reader = run_path(str(free / "read.py"))
    result = reader["check"]()
    assert result[8] == 23 and result[9] == 3
    with pytest.raises(KeyError):
        reader["forecast"](7)


def test_receipt_ratios_and_failed_transfer():
    run_path(str(HERE / "receipt_ratio.py"))["check"]()
