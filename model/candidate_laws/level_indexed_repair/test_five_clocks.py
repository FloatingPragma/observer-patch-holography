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


SEVEN = run_path(str(HERE / "joined_clocks.py"))


def test_two_round_trips_cancel_clock_origins_without_reciprocity():
    # Match the two exchanges independently of the order graph. Indices start at zero.
    h = SEVEN["GAP"]
    readings = []
    for early, (row, roster) in zip((1, 0), FIVE["histories"]()):
        words = {u: bytes.fromhex(row["words"][str(u)]) for u in (16, 33, 52)}
        local = {u: dict(SEVEN["dates"](u, word, h, 0)) for u, word in words.items()}
        for u, i, v, j in (
            (16, 6+early, 33, 5+early), (33, 8+3*early, 16, 11+early),
            (52, 9, 33, 6+early), (33, 10, 52, 10),
        ):
            a, b = words[u][i], words[v][j]
            assert a < 3 <= b and roster[str(u)][0][a] == v and roster[str(v)][1][b-3] == u
            assert words[u][:i].count(a) == words[v][:j].count(b)
        readings.append((
            local[16][11+early]-local[16][6+early],
            local[52][10]-local[52][9],
            local[33][6+early]-local[33][5+early],
            local[33][8+3*early]-local[33][10],
        ))
    assert tuple(a-b for a, b in zip(*readings, strict=True)) == (3*h, 0, 0, 3*h)


def test_different_return_intervals_both_fit_the_same_order():
    row, roster = next(FIVE["histories"]())
    h, unit = SEVEN["GAP"], SEVEN["UNIT"]
    assert SEVEN["compare"](row, roster, h, True)[0] > 4000
    word = bytes.fromhex(row["words"]["18"])
    assert word[11:14] == bytes((3, 4, 5))
    for shift in (0, unit//2+3*h):
        local = dict(SEVEN["dates"](18, word, h, shift))
        assert local[13]-local[12] == unit//2-3*h+shift
        for i in (12, 13, 16):
            stream = SEVEN["dates"](18, word[:i+1], h, shift)
            assert next(t for j, t in stream if j == i) == local[i]


def test_common_gap_fails_at_the_upper_endpoint_and_after_a_short_burst():
    histories = FIVE["histories"]()
    next(histories)
    late, _ = next(histories)
    word = bytes.fromhex(late["words"]["33"])
    cap = SEVEN["END"]
    for gap in (cap-2, cap, cap+2):
        t = dict(SEVEN["dates"](33, word, gap, 0))
        assert t[655]-t[654] == SEVEN["UNIT"]-312*gap
    read = FIVE["R"]
    panel = next(iter(read["load"](HERE / "replies.json.gz", read["DIGEST"]).values()))
    early = bytes.fromhex(panel["arms"]["1/14/0/0"]["words"]["33"])
    assert SEVEN["reversal"](early) and not SEVEN["reversal"](word)


def test_scale_free_ratio_and_same_record_control():
    other = run_path(str(HERE / "issue_pair/reverse/adjust.py"))
    row, roster = next(FIVE["histories"]())
    h, unit = SEVEN["GAP"], SEVEN["UNIT"]
    for book in (row, SEVEN["later"](roster)[0][0]):
        words = {u: bytes.fromhex(book["words"][str(u)]) for u in (18, 35, 52)}
        for shift in (-unit//2+3*h, 0, unit//3, unit//2+3*h, unit):
            local = {u: dict(SEVEN["dates"](u, w, h, shift)) for u, w in words.items()}
            a, x, y, z = SEVEN["gap_test"](words, local, h, shift)
            if shift in (-unit//2+3*h, unit):
                assert min(x, z) == 0
            else:
                # 3r > 1+sqrt(7), with r the larger local ratio.
                p, q = (a, x) if a*z >= y*x else (y, z)
                assert 3*p > q and (3*p-q)**2 > 7*q*q
        for u, i, gap in ((18, 17, 1536), (52, 10, 1538)):
            dates = dict(other["chart"](u, words[u]))
            assert dates[i+2]-dates[i+1] == dates[i+1]-dates[i] == gap
