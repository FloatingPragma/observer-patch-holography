"""Replay the observer comparisons on 1486 and the visibility bounds."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).resolve().parent / "openRSI"


@pytest.mark.parametrize(
    "reader",
    [
        "dark_holds",
        "contrast_switch",
        "four_levels",
        "price_rank",
        "two_links",
        "payout_lag",
    ],
)
def test_receipt_clocks(reader):
    run_path(str(HERE / "thermal" / "shells" / (reader + ".py")), run_name="__main__")


@pytest.mark.parametrize("reader", ["poles", "reference_floor", "sharp_reference"])
def test_visibility_calibration(reader):
    run_path(str(HERE / "clock" / (reader + ".py")), run_name="__main__")
