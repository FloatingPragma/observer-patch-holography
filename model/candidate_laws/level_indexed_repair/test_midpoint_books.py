"""Cross-check two readings of the same exchange and the one-way pilot."""

from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).parent / "openRSI/relay_work/midpoints"


def test_midpoint_books_and_single_omissions():
    run_path(str(HERE / "verify.py"))["check"]()


def test_only_one_station_flips_or_loses_a_label():
    test = run_path(str(HERE / "verify.py"))
    # One exchange in each direction. Erasing the first received bit must fail.
    layout = {0: ([1, 2, 2], [1, -1, -1]), 1: ([0, 2, 2], [0, -1, -1])}
    good = {0: bytes([8, 11]), 1: bytes([11, 8])}
    assert test["match"](layout, good, 2) == 2
    with pytest.raises(AssertionError):
        test["match"](layout, {**good, 1: bytes([3, 8])}, 2)
    with pytest.raises(AssertionError):
        test["T"]["slots"]([1, 2, 3], [3, 2, 1], 1)


def test_transmitter_spread():
    run_path(str(HERE / "transmitter.py"))["check"]()
