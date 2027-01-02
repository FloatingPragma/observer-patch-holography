"""Check the adaptive and positive payer reports on opening 1522."""

from pathlib import Path
from runpy import run_path


def test_adaptive_trip_reports():
    read = Path(__file__).resolve().parent / "openRSI/next_trip/reports.py"
    assert run_path(str(read))["check"]()["hit"] == 44
