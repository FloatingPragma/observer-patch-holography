"""Check the two-relay decoder and grants hidden from the other observers."""

from pathlib import Path
from runpy import run_path


def test_balance_meter():
    test = run_path(str(Path(__file__).parent / "openRSI/phase_marks/balance_meter.py"))
    test["check"]()
