"""Replay the complete and bounded three-payer comparisons."""

from pathlib import Path
from runpy import run_path


def test_payer_clocks():
    run_path(str(Path(__file__).parent / "openRSI/steady/payers.py"))["check"]()
