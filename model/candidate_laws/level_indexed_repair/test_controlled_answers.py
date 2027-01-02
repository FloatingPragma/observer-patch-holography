"""Retained reports and two different choices of what U can predict."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent / "openRSI" / "commands"


def test_passive_forecasts():
    run_path(str(HERE / "orders.py"))["check"]()


def test_larger_enrollment():
    run_path(str(HERE / "order_limit.py"))["check"]()


def test_native_records_and_permutations():
    # Rechecks the input records from orders_read before comparing the extensions.
    run_path(str(HERE / "mix.py"))["check"]()


def test_late_questions():
    run_path(str(HERE / "late.py"))["check"]()


def test_peer_mark_at_c():
    run_path(str(HERE / "marks.py"))["check"]()


def test_two_controller_readings():
    run_path(str(HERE / "readers.py"))["check"]()


def test_local_release_and_early_receipt():
    run_path(str(HERE / "ticks.py"))["check"]()
