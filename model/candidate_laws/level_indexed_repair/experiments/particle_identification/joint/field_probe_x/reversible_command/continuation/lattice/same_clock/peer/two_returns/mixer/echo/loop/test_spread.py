"""The order can distinguish two five-percent clock caps without a steady sender."""

from pathlib import Path
from runpy import run_path


def test_clock_variation():
    assert run_path(str(Path(__file__).with_name("spread.py")))["check"]() == 120134
