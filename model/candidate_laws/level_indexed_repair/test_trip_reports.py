"""Check the adaptive and positive payer reports on opening 1522."""

from pathlib import Path
from runpy import run_path


def test_adaptive_trip_reports():
    read = Path(__file__).resolve().parent / "openRSI/next_trip/reports.py"
    assert run_path(str(read))["check"]()["hit"] == 44


def test_reporting_purchases():
    here = Path(__file__).resolve().parent / "openRSI/next_trip"
    for name in ("post.py", "bounds.py", "delivery.py"):
        run_path(str(here / name), run_name="__main__")


def test_each_endpoint_predicts_the_trip():
    script = Path(__file__).resolve().parent / "openRSI/next_trip/direct.py"
    run_path(str(script))["check"]()


def test_later_release_payers():
    script = Path(__file__).resolve().parent / "openRSI/next_trip/later.py"
    run_path(str(script))["check"]()
