"""Standalone comparisons of delivered clocks and measured directions."""

from pathlib import Path
from runpy import run_path

SWITCH = Path(__file__).parent / "openRSI/switch"
RACE = run_path(str(SWITCH / "race.py"))["RACE"]
ARRIVAL = SWITCH / "transit/intake/dial/radar/inquiry/arrival"


def test_work_angle_and_transferred_clocks():
    run_path(str(RACE / "sight.py"))["check"]()


def test_delivery_totals_at_18():
    run_path(str(RACE / "bracket.py"))["check"]()


def test_waits_at_23():
    run_path(str(ARRIVAL / "waits.py"))["check"]()
