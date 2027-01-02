"""Recheck the matched books and conditional parity experiment."""

from pathlib import Path
from runpy import run_path


def test_parity_work():
    test = run_path(str(Path(__file__).parent / "openRSI/phase_marks/parity_work.py"))
    test["check"]()
