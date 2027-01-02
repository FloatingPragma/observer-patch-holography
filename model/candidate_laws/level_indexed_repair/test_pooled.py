"""Test work recovery across an unfinished exposure and the price of a triple."""

from pathlib import Path
from runpy import run_path


def test_pooled():
    root = Path(__file__).parent / "openRSI/phase_marks"
    for name in ("pooled", "resets"):
        run_path(str(root / f"{name}.py"))["check"]()
