"""Check a clock calibration against both signed arms of the source experiment."""
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).parent / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
    "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
    "work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals"
)


def test_clock_transfer_on_both_sources():
    lab = run_path(str(HERE / "read.py"))
    assert lab["check"]() == {"3,3,0,0,0": 1200, "4,1,1,0,0": 1088, "4,0,1,0,1": 1200}
    assert lab["original"]() == 115971


def test_occupied_turns_and_single_grant_returns():
    lab = run_path(str(HERE / "turns/read.py"))
    ordinary = (130, 320, 342, 67, [(1, 0), (1, 12), (63, 0), (63, 54)])
    changed = (132, 332, 346, 67, [(1, 12), (63, 0), (63, 32)])
    assert lab["check"]() == {
        "3,3,0,0,0": ordinary, "4,1,1,0,0": changed, "4,0,1,0,1": ordinary}


def test_identically_priced_clocks_at_the_initial_neighbours():
    from fractions import Fraction

    lab = run_path(str(HERE / "turns/opening/read.py"))
    assert lab["check"]() == [
        (-2, 7, Fraction(119, 16)), (2, 8, Fraction(135, 16)),
        (2, 9, Fraction(151, 16)), (-2, 9, Fraction(151, 16))]


def test_enclosed_reply_and_mark_controls():
    from fractions import Fraction as F

    lab = run_path(str(HERE / "turns/relay/read.py"))
    assert lab["check"]() == (
        {"free": 112, "pilot": 110629, "control": 110533},
        [(F(32, 137), F(32, 135)), (F(256, 1225), F(256, 1207))])


def test_later_continuations_constrain_the_original_reply():
    from fractions import Fraction as F

    lab = run_path(str(HERE / "turns/relay/continuation/read.py"))
    assert lab["check"]() == (2, 2049, [
        (F(1024, 4353), F(1024, 4351)),
        (F(8192, 38921), F(8192, 38903)),
        (F(20449280, 20480009), F(20449280, 20479991))])


def test_first_shot_in_a_fully_occupied_word():
    lab = run_path(str(HERE / "turns/relay/occupied/read.py"))
    assert lab["check"]() == (110812, 73)


def test_paid_clocks_against_later_enclosures():
    from fractions import Fraction as F

    lab = run_path(str(HERE / "turns/relay/occupied/counts/read.py"))
    assert lab["check"]() == (2, 36954, 12, (F(1, 3), F(1, 6)))


def test_equal_flight_on_occupied_replies():
    lab = run_path(str(HERE / "turns/relay/occupied/flight/read.py"))
    assert lab["check"]() == {"payments": 73908, "vertices_per_source": 5,
                              "flight_threshold": "1/148"}


def test_credit_lag_on_reserved_budgets():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/read.py"))
    assert lab["check"]() == (224678, 1756336, 26)


def test_equal_flight_with_the_receipt_moved():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/timing.py"))
    assert lab["check"]() == (2, 37678)


def test_clock_intervals_recovered_from_funding_at_33():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/bids.py"))
    assert lab["check"]() == (58, 3938848, 11164, 219)


def test_common_flight_and_measured_clock_bounds_together():
    from fractions import Fraction as F

    lab = run_path(str(HERE / "turns/relay/occupied/insert/joint.py"))
    assert lab["check"]() == (2, F(47, 438))


def test_traffic_switch_on_the_same_two_observer_books():
    from fractions import Fraction as F

    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/read.py"))
    assert lab["check"]() == (1559616, 340, F(1329, 328))


def test_interchanging_the_two_readers_shortages():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/blocks.py"))
    assert lab["check"]() == (4, 255, 2040)


def test_extra_travel_or_local_phase_on_the_same_work_records():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/flight.py"))
    assert lab["check"]() == (2, 260165, 662)


def test_dates_fixed_as_each_receipt_arrives_at_33():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/read.py"))
    assert lab["check"]() == (72, 1358148)


def test_fourth_observer_reverses_the_order_of_two_arrivals():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/reversal.py"))
    assert lab["check"]() == (4, 31, 36)


def test_clock_comparison_after_adding_the_last_receipt():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/common.py"))
    # Exercise both arms of the new intervention. The standalone check
    # covers all 38 lists and both pricing choices through clearance.
    reader = lab["R"]
    old = reader["load"](lab["HERE"].parent / "books.json.gz", reader["T"]["DIGEST"])
    data = reader["load"](lab["HERE"] / "middle.json.gz", reader["MIDDLE"])
    for name in old:
        for early in (True, False):
            row = data[name]["arms"][f"{int(early)}/33/0/1"]
            net = lab["graph"](row, old[name]["roster"], early)
            assert lab["solve"](net, 2, 4, True)
            assert not lab["solve"](net, 0, 0, True)
            net = lab["graph"](row, old[name]["roster"], early, False)
            assert lab["solve"](net, 0, 2, True)


def test_second_reply_identity_and_fourth_clock():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/fourth_clock.py"))
    data = lab["capture"]()
    assert lab["reports"](data) == 32
    reader = lab["R"]
    old = reader["load"](lab["HERE"].parent / "books.json.gz", reader["T"]["DIGEST"])
    name = next(iter(old))
    roster = old[name]["roster"]
    for sign in (0, -1):
        lab["verify"](old[name]["arms"]["early-full"], roster, 1, sign)
    for early in (0, 1):
        lab["verify"](data[name][f"{early}/0/1/1"], roster, early)


def test_third_recipient_reads_the_missing_group():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/third.py"))
    data = lab["purchases"]()
    assert lab["forecast"](data) == 16
    reader = lab["R"]
    old = reader["load"](lab["HERE"].parent / "books.json.gz", reader["T"]["DIGEST"])
    name = next(iter(old))
    counts = lab["Counter"]()
    for key, row in data[name].items():
        lab["compare"](row, old[name]["roster"], int(key[0]), counts, solve=key in ("1/0/0", "1/1/0"))
    assert (counts["marks"], counts["gaps"], counts["miss"]) == (608, 600, 124)


def test_passive_reports_available_at_16():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/via_read.py"))
    assert lab["check"]() == 48


def test_second_issue_reaches_seven_with_a_distinguishing_stamp():
    lab = run_path(str(HERE / "turns/relay/occupied/insert/traffic/prefix/seven_read.py"))
    assert lab["check"](solve=False) == (12, 0)
