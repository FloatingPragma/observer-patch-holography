"""Replay the observer comparison checks independently of the native acquisitions."""

from pathlib import Path
from runpy import run_path
import sys

import pytest

HERE = Path(__file__).resolve().parent / "openRSI"


@pytest.mark.parametrize("reader", ["advance", "five", "hub", "admission"])
def test_earlier_payments_and_grant_order(reader, monkeypatch):
    path = HERE / "shared_entropy" / (reader + ".py")
    monkeypatch.setattr(sys, "argv", [str(path)])
    run_path(str(path))["verify"]()


def test_serial_departures_and_intake():
    run_path(str(HERE / "relay_work" / "serial.py"))["check"]()
