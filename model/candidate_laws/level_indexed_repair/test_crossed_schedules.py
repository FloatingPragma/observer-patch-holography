"""Check joint entropy changes at two unchanged local tables."""

from pathlib import Path
from runpy import run_path


def test_crossed_schedules():
    base = Path(__file__).resolve().parent
    script = base / "openRSI" / "community" / "forks" / "comparison" / "crossed.py"
    run_path(str(script))["verify"]()
