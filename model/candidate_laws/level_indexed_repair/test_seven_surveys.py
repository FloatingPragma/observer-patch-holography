"""Recheck the seven fixed-volume comparisons and the D2 control."""

from pathlib import Path
from runpy import run_path


def test_seven_surveys():
    base = Path(__file__).resolve().parent
    script = base / "openRSI" / "community" / "forks" / "comparison" / "seven.py"
    run_path(str(script))["verify"]()
