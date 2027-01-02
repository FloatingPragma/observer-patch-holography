"""Exercise exact joint thermal checks and sequential tests on the paid cycles."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent / "openRSI/thermal"


def test_joint_thermal():
    run_path(str(HERE / "joint.py"))["check"]()


def test_repeat_cost():
    run_path(str(HERE / "repeat.py"))["check"]()
