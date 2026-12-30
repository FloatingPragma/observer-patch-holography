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


def test_two_local_gaps_at_the_extremes():
    for value, dates in zip((125, 135), ACTIVE["CLOCK"]["extremes"](), strict=True):
        first, _, second, third, *_ = dates[62737]
        assert 12*(second-first) == value*(third-second)
        # No integer rounding when expanding the block for the comparison.
        ordinary = ACTIVE["predict"](dates, ())
        assert ordinary.keys() == ACTIVE["LOG"].keys()
        row = ordinary[62737]
        assert 4*(row[2][0]-row[0][0]) == value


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


def test_endpoint_instruments():
    free = (Path(__file__).parent / "experiments/source_cone_geometry/free_release"
            / "ow26_closure/enclosed_current/free_path/nested_clocks")
    reader = run_path(str(free / "local/read.py"))
    assert reader["read"]()[None] == 108
    order = reader["local_order"]
    # At home 3 the other observer turns on 8, then 16. Test every
    # interleaving, including those absent from these 151 launches.
    for i, first in enumerate((0, 8, 24)):
        for j, last in enumerate((0, 8, 24)):
            if j < i:
                continue
            tape = bytes((3 | first << 3, 0, 3 | first << 3, 1, 3 | last << 3))
            result = order(3, tape.hex())
            assert result == (23,)*i + (3,) + (23,)*(j-i) + (3,) + (23,)*(2-j)
    with pytest.raises(ValueError):
        order(3, "03")
    with pytest.raises(AssertionError):
        order(3, "030383")  # Closing mark without an opening mark.
    with pytest.raises(AssertionError):
        order(3, "434303")  # A previously delivered opening mark disappears.


def test_receipt_ratios_and_failed_transfer():
    run_path(str(HERE / "receipt_ratio.py"))["check"]()
