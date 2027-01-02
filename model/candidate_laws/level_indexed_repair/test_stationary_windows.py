"""Check signed observer windows and the exact visibility calibration."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).resolve().parent
CLOCKS = HERE / "openwave/anchor_test/full_opening/exits/rhythm/clocks"


@pytest.mark.parametrize(
    "path",
    (
        CLOCKS / "phases.py",
        CLOCKS / "switched" / "read.py",
        HERE / "openRSI" / "clock" / "thirty.py",
    ),
)
def test_recorded_windows_and_bounds(path):
    run_path(str(path), run_name="__main__")
