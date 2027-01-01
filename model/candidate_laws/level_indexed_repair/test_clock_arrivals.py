"""Replay clock arrivals independently of the other clock panels."""

from pathlib import Path
from runpy import run_path


def test_clock_arrivals():
    path = Path(__file__).parent / "openRSI/switch/transit/intake/dial/radar/within.py"
    run_path(str(path))["check_clock_arrivals"]()
