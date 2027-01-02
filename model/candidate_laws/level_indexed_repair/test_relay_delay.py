"""Check the return order, the delayed choice and the competing clock fits."""

from pathlib import Path
from runpy import run_path


def test_relay_delay():
    replay = run_path(str(Path(__file__).parent / "openRSI/phase_marks/relay_delay.py"))
    replay["check"]()
