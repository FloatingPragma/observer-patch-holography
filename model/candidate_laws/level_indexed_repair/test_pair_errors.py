"""Test U's reports and the private choice conditions separately."""

from pathlib import Path
from runpy import run_path


def test_pair_errors():
    test = run_path(str(Path(__file__).parent / "openRSI/commands/pair_errors.py"))
    test["check_books"]()
    test["check_seed"]()
    test["check_partner"]()
