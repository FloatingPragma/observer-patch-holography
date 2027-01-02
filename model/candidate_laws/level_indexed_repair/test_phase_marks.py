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
