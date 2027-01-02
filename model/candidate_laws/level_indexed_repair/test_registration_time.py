"""Test the matched arrivals and the time from funding to the next receipt."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent / "openRSI/phase_marks"


def test_two_arrivals():
    run_path(str(HERE / "catch_up.py"))["check"]()


def test_registration_time():
    run_path(str(HERE / "registration.py"))["check"]()
