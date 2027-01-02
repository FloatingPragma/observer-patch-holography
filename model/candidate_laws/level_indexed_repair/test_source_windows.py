"""Verify the two counts, four receipt windows and thermal energy bound."""

from pathlib import Path
from runpy import run_path


def test_source_windows():
    replay = Path(__file__).parent / "openRSI/thermal/source_windows.py"
    run_path(str(replay))["check"]()
