"""Audit the optical capture from observer words, without a native simulation."""

from pathlib import Path
from runpy import run_path
import subprocess
import sys

import pytest


HERE = Path(__file__).parent / "experiments/particle_identification/matter/signed/catch_return"


@pytest.mark.parametrize("reader", ["radius.py", "starts.py", "work.py"])
def test_optical_books(reader):
    subprocess.run([sys.executable, "-IBS", str(HERE / reader)], check=True)


def test_source_without_guide():
    reader = run_path(str(HERE / "starts.py"))
    instrument = reader["common_readers"]()

    class Requests(dict):
        def get(self, station, default):
            asked.append(station)
            return super().get(station, default)

    # The first payers into 2037 come by different contacts.
    # Silence at 2047 must not mask a launch earlier on the other guide.
    for sign, starts in ((-1, (1940, 2042)), (1, (1940, 2038))):
        path, _ = reader["guide"](sign)
        for u in starts:
            asked = []
            books = Requests(reader["bilateral"](path[path.index(u):]))
            guess, count = reader["locate_unknown"](instrument, books)
            assert guess == u and len(set(asked)) == len(asked) == count <= 12
            assert set(asked) <= set(instrument[0])

    # The receipts downstream of the fork are essential to the proof.
    reader["rows"]["-1/flight"]["capture"]["32676874"] = "00"
    with pytest.raises(AssertionError):
        reader["guide"](-1)


def test_meter_overlap_breaks_transfer():
    work = run_path(str(HERE / "work.py"))
    meter = work["data"]["-1/flight"]
    assert "1940" not in meter["roster"]
    meter["roster"]["1940"] = meter["roster"].pop("32676874")
    with pytest.raises(AssertionError):
        work["check"](-1)
