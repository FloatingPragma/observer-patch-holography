"""Test the four-label visibility and loss construction."""

from pathlib import Path
from runpy import run_path


def test_walsh_loss():
    test = run_path(str(Path(__file__).parent / "openRSI/commands/walsh_loss.py"))
    test["check"]()


def test_walsh_further():
    test = run_path(str(Path(__file__).parent / "openRSI/commands/walsh_further.py"))
    test["check"]()
