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


def test_phase_proportions_from_the_grant_experiment():
    lab = run_path(str(HERE / "turns/read.py"))
    # Period, phases, flight and source delivery, all in half slots.
    grids = (
        (122, (0, 4, 30, 90, 92, 118), 29, 13),
        (204, (0, 4, 10, 114, 116, 122), 12, 6),
        (204, (0, 4, 10, 114, 128, 134), 24, 12),
    )
    for grid in grids:
        measured = lab["check"](*grid)
        assert {k: v[:3] for k, v in measured.items()} == {
            "3,3,0,0,0": (130, 320, 342), "4,1,1,0,0": (132, 332, 346),
            "4,0,1,0,1": (130, 320, 342)}
    # Before buying the source both ends use their third issue.
    assert [2*(p[3]-p[2])-t for t, p, _, _ in grids] == [-2, 4, 4]
    first = run_path(str(HERE / "turns/opening/read.py"))
    assert first["opening"](grids[1:]) == (620, 162)
