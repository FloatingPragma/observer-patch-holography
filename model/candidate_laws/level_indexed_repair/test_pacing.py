"""Check the two clock comparisons against repeated balanced purchases."""

from pathlib import Path
from runpy import run_path


def test_pacing():
    run_path(str(Path(__file__).parent / "openRSI/thermal/pacing.py"))["check"]()
