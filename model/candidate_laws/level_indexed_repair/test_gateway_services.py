"""Replay gateway services independently of the other clock panels."""

from pathlib import Path
from runpy import run_path


def test_gateway_services():
    path = Path(__file__).parent / "openRSI/switch/transit/intake/dial/radar/within.py"
    run_path(str(path))["check_gateway_services"]()
