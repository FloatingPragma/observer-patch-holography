"""Run the finite observer comparisons and the separate process examples."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).resolve().parent / "openRSI"


@pytest.mark.parametrize(
    "reader", ["thirteen", "return_sectors", "separate", "six_fringes"]
)
def test_local_times(reader):
    run_path(str(HERE / "thermal" / "shells" / (reader + ".py")), run_name="__main__")


@pytest.mark.parametrize("reader", ["signed_arrows", "example"])
def test_process_inequalities(reader):
    run_path(str(HERE / "menus" / (reader + ".py")), run_name="__main__")
