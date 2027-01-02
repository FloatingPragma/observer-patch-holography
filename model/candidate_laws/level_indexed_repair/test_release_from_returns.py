"""Observer windows and the proposed minimum release at 19."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent / "openRSI/phase_marks"


def test_release_from_returns():
    run_path(str(HERE / "fall.py"))["check"]()
