"""Check the two 1486 preparations and the independent flight controls."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent / "openRSI" / "phase_marks"


def test_message_levels():
    run_path(str(HERE / "levels.py"))["check"]()


def test_six_marks():
    run_path(str(HERE / "five.py"))["check"]()


def test_flight_controls():
    run_path(str(HERE / "flights.py"))["check"]()


def test_order_on_ring_and_free_paths():
    functions = run_path(str(HERE / "order.py"))
    functions["probes"]()
    functions["ring"]()


def test_spending_at_23():
    run_path(str(HERE / "beam.py"), run_name="__main__")


def test_contacts_and_three_tidal_traces():
    run_path(str(HERE / "kicks.py"))["check"]()


def test_longitudinal_triangle():
    triangle = run_path(str(HERE / "tri.py"))
    for positive in (True, False):
        triangle["check"](positive)


def test_one_update_across_the_704_settings():
    run_path(str(HERE.parent / "first_tick" / "device.py"))["check"]()
