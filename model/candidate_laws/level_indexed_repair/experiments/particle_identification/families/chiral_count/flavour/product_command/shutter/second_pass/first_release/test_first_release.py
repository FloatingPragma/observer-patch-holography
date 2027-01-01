"""The source comparison and the earlier witness use only deposited observer books."""

from pathlib import Path
from runpy import run_path


def test_first_release():
    reader = run_path(str(Path(__file__).with_name("read.py")))
    assert reader["check"]() == (
        ((1, 0, 2), (1, 2), (0, 2), 11),
        ((2, 0, 1), (2, 1), (2, 0), 12),
    )
