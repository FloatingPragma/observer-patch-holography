"""Verify the two remote readings against the local balance meter."""

from pathlib import Path
from runpy import run_path


def test_leaf_distance():
    test = run_path(str(Path(__file__).parent / "openRSI/phase_marks/leaf_distance.py"))
    test["check"]()
