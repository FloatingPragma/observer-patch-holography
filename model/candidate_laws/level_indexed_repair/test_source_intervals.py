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
