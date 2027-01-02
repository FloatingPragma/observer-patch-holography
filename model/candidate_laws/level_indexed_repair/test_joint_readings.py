"""Replay two calibrations of the same records at 33 and 38."""

from pathlib import Path
from runpy import run_path


def test_two_directed_reports_from_unsigned_counts():
    here = Path(__file__).resolve().parent / "openRSI/community/forks/comparison"
    censuses = run_path(str(here / "joint_gain.py"))["check"]()
    run_path(str(here / "outer.py"))["check"](censuses)
