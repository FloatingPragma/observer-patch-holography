"""Check payment pasts, paired enclosures and the third clock at 8."""

from pathlib import Path
from runpy import run_path


def test_past_93():
    run_path(str(Path(__file__).parent / "openRSI/thermal/past_93.py"))["check"]()
