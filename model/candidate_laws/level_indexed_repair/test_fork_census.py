"""Check local sampling, controls and cross-clock forecasts on archived books."""

from pathlib import Path
from runpy import run_path
import sys

BASE = Path(__file__).resolve().parent / "openRSI"
FORKS = BASE / "community" / "forks"
ENTROPY = BASE / "shared_entropy"


def test_full_census():
    run_path(str(FORKS / "read.py"))["check"]()


def test_pooled_counterexample():
    run_path(str(FORKS / "mixtures.py"))["check"]()


def test_upstream_forecasts():
    run_path(str(FORKS / "upstream.py"))["check"]()


def test_selected_loop(monkeypatch):
    path = ENTROPY / "fork.py"
    monkeypatch.setattr(sys, "argv", [str(path)])
    run_path(str(path), run_name="__main__")


def test_two_clocks():
    run_path(str(ENTROPY / "outer.py"))["check"](False)
