"""Replay timing and contrast predictions with independent controls."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).resolve().parent / "openRSI"


@pytest.mark.parametrize(
    "reader",
    [
        "transfer_eight",
        "refit_eight",
        "one_more_price",
        "opposite_cuts",
        "free_sector",
        "reciprocal",
        "half_gap",
        "double_window",
    ],
)
def test_local_prices_and_order(reader):
    run_path(str(HERE / "thermal" / "shells" / (reader + ".py")), run_name="__main__")


@pytest.mark.parametrize("reader", ["mixed_ball", "two_anchors"])
def test_mixed_contrasts(reader):
    run_path(str(HERE / "clock" / (reader + ".py")), run_name="__main__")
