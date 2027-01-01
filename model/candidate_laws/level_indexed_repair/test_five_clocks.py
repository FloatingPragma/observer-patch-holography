"""Cross-check the five proposed clocks against independent endpoint records."""
from pathlib import Path
from runpy import run_path

import pytest

HERE = (
    Path(__file__).parent / "experiments"
    / "source_cone_geometry/free_release/ow26_closure/enclosed_current"
    / "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep"
    / "higher_dose/signed_clock/source_transfer/source_reading"
    / "adjacent_response/same_flight_prices/work_chart/source_meter"
    / "source_profile/exterior_flights/bearings/two_stars/repeated"
    / "intervals/turns/relay/occupied/insert/traffic/prefix"
)
FIVE = run_path(str(HERE / "five.py"))
T = FIVE["UNIT"]


def test_identical_first_reports_need_different_flights_on_the_old_clock():
    read = FIVE["R"]
    for panel in read["load"](HERE / "replies.json.gz", read["DIGEST"]).values():
        assert FIVE["indistinguishable"](panel) == 6


def test_both_rotations_and_strict_bounds():
    read = FIVE["R"]
    _, roster = next(FIVE["histories"]())
    panel = next(iter(read["load"](HERE / "replies.json.gz", read["DIGEST"]).values()))
    for arm in ("1/14/0/0", "0/14/0/0"):
        row = panel["arms"][arm]
        FIVE["necessity"](row, roster)
        assert FIVE["verify"](row, roster)[0] > 1900
        word = bytes.fromhex(row["words"]["33"])
        # Price 1/4 collapses the late issue onto the preceding receipt.
        dates = dict(FIVE["dates"](33, word, 1, T//4))
        if word[1] == 4:
            assert dates[7] == dates[8]
        else:
            assert dates[8] < dates[9]


def test_direct_clock_at_79_needs_the_foreign_count():
    third = run_path(str(HERE / "third.py"))
    rows = next(iter(third["purchases"]().values()))
    _, roster = next(FIVE["histories"]())
    later, now = rows["0/0/0"], rows["0/1/0"]
    assert later["front"][91] == 173 and now["front"][91] == 171
    for row in (later, now):
        assert FIVE["at79"](row, roster, 1, T//6)
    mixed = dict(later, front=now["front"])
    with pytest.raises(AssertionError):
        FIVE["at79"](mixed, roster, 1, T//6)


def test_fifth_clock_needs_no_next_operation():
    row, _ = next(FIVE["histories"]())
    word = bytes.fromhex(row["words"]["52"])
    stream = FIVE["dates"]
    events = list(stream(52, word, 1, T//6))
    for k in (0, 10, 112, len(events)-1):
        i, t = events[k]
        other = stream(52, word[:i+1], 1, T//6)
        assert next(v for j, v in other if j == i) == t
    with pytest.raises(AssertionError, match="Incomplete clock window"):
        list(stream(52, word[:30], 1, T//6))
