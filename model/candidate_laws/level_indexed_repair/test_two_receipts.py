"""Transfer calibration across openings on the Level 0 sphere."""

from pathlib import Path
from runpy import run_path


def test_two_receipts_on_both_priorities():
    path = Path(__file__).resolve().parent / "openwave/two_receipts/read.py"
    run_path(str(path))["check"]()
