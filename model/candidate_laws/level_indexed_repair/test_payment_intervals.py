"""Check ticket calibration, separate local instruments and the memory control."""

from pathlib import Path
import runpy

WIRE = Path(__file__).parent / "experiments/collective_current/flight_clocks/contact_clocks/widths/wire"


def test_whole_sphere_passage_space_and_missing_return():
    ticket = runpy.run_path(str(WIRE / "tickets.py"))
    assert ticket["calibration"]() == (1200, 108, 72, 1091, 1092, 1091)


def test_separate_contacts_and_receiving_delay():
    ticket = runpy.run_path(str(WIRE / "tickets.py"))
    counts, example = ticket["earlier"]()
    assert counts == {"both": 16156, "one": 480, "neither": 626, "short": 34}
    assert example == ([(2, 1), (3, 2)], 2, 2)
    assert ticket["receiving_delay"]() == [(8, 9), (8, 8)]


def test_private_prediction_of_funded_reference_count():
    ticket = runpy.run_path(str(WIRE / "tickets.py"))
    groups, changes = ticket["score"]()
    assert groups == {
        "funded": {"runs": 64, "total": 658, "tested": 238, "credit": 238,
                   "outside": 408, "unlinked": 12, "miss": 0},
        "control": {"runs": 64, "total": 520, "tested": 204, "credit": 204,
                    "outside": 312, "unlinked": 4, "miss": 170},
    }
    assert changes == {0: 6}


def test_moving_the_release_and_splitting_the_signal():
    release = runpy.run_path(str(WIRE / "release.py"))
    assert release["score"]() == {(1, 1): 8, (2, 2): 8, (2, 1): 16}


def test_the_sender_needs_one_bit_in_the_paired_comparison():
    stamps = runpy.run_path(str(WIRE / "stamps.py"))
    assert stamps["score"]() == {"previous": 32, "fresh": 32, "identical": 16, "refused": 32}


def test_separating_reciprocal_travel_and_local_handling():
    flight = runpy.run_path(str(WIRE / "flight.py"))
    assert flight["audit"]() == (54, 37, 17, 54, 282)
