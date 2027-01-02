"""Check the observer 19 brackets and the local release controls."""

from pathlib import Path
from runpy import run_path


def test_release_19():
    run_path(str(Path(__file__).parent / "openRSI/thermal/release_19.py"))["check"]()
