"""Replay gateway clocks independently of the other clock panels."""

from pathlib import Path
from runpy import run_path


def test_gateway_clocks():
    path = Path(__file__).parent / "openRSI/switch/transit/intake/dial/radar/within.py"
    run_path(str(path))["check_gateway_clocks"]()
