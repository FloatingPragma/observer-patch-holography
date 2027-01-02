"""Independent-source relay comparisons and a finite protocol with local memory."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).parent / "openRSI/community"


def test_settings():
    run_path(str(HERE / "settings.py"))["check"]()


def test_four():
    run_path(str(HERE / "four.py"))["check"]()


def test_matching():
    run_path(str(HERE / "matching.py"))["check"]()


def test_biased_sources():
    run_path(str(HERE / "flags.py"), run_name="__main__")


def test_two_label_limit():
    for name in ("third.py", "two_limit.py", "retained.py"):
        run_path(str(HERE / name))["check"]()


def test_asymmetric():
    run_path(str(HERE / "asymmetric.py"))["check"]()
