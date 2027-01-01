"""Cross-check the grant clocks against the paid source and a new release."""

from pathlib import Path
from runpy import run_path


LAB = Path(__file__).parent / "experiments"
HERE = LAB / (
    "source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
    "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
    "work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals"
)
PAUSE = LAB / (
    "particle_identification/joint/field_probe_x/reversible_command/continuation/"
    "lattice/same_clock/peer/two_returns/pause"
)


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


def test_new_grant_against_all_narrowest_predictions():
    lab = run_path(str(PAUSE / "narrow.py"))
    assert lab["check"]() == {662994: (48, 12), 1728332: (48, 12)}
