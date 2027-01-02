"""The thermal dimension at finite sample count and at the transition."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent / "openRSI/thermal"


def test_grouped_dates():
    run_path(str(HERE / "crossover.py"))["check"]()


def test_critical_errors():
    run_path(str(HERE / "critical.py"))["check"]()
