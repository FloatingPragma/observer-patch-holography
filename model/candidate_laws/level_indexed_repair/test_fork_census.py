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


def test_forecasts_from_local_gaps():
    run_path(str(FORKS / "pulses.py"), run_name="__main__")


def test_source_and_restoring_purchases():
    run_path(str(FORKS / "source" / "read.py"))["check"]()


def test_work_and_door_entropy(monkeypatch):
    path = FORKS / "price.py"
    monkeypatch.setattr(sys, "argv", [str(path)])
    run_path(str(path), run_name="__main__")
    run_path(str(FORKS / "source_price.py"), run_name="__main__")


def test_local_inference_and_path_forecasts():
    for name in ("cut.py", "rival.py", "sharp.py", "recover.py"):
        run_path(str(FORKS / "source" / name), run_name="__main__")


def test_information_at_the_leaf():
    run_path(str(FORKS / "comparison" / "read.py"))["check"]()


def test_work_from_clocks():
    run_path(str(FORKS / "comparison" / "clock.py"))["check"]()


def test_funded_leaf_reports():
    run_path(str(FORKS / "comparison" / "advance.py"))["check"]()


def test_feedback_and_geometry():
    for script in ("calls.py", "nested.py", "hull.py", "sixth.py", "direct.py", "cap.py"):
        run_path(str(FORKS / "comparison" / script))["check"]()


def test_joint_ceilings_and_bearings():
    folder = FORKS / "comparison"
    run_path(str(folder / "dense.py"))["verify"]()
    for script in ("local.py", "together.py", "optical.py"):
        run_path(str(folder / script))["check"]()


def test_two_local_frames():
    for script in ("frames.py", "colours.py", "memory.py"):
        run_path(str(FORKS / "comparison" / script))["check"]()


def test_transfer_and_sequential_reports():
    for script in ("cross.py", "next.py", "history.py"):
        run_path(str(FORKS / "comparison" / script))["check"]()


def test_neighbour_reports(monkeypatch):
    path = FORKS / "comparison" / "masks.py"
    monkeypatch.setattr(sys, "argv", [str(path)])
    run_path(str(path), run_name="__main__")
