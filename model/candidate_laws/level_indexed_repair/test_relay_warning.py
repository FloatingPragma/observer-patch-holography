"""Verify both priorities of the 1486 command-one warning and threshold."""

from pathlib import Path
from runpy import run_path


def test_relay_warning():
    reader = Path(__file__).parent / "openRSI/thermal/shells/warning.py"
    run_path(str(reader))["check"]()
