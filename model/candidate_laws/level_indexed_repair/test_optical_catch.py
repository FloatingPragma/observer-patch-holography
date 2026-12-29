"""Audit the optical capture from observer words, without a native simulation."""

import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys

import pytest


HERE = Path(__file__).parent / "experiments/particle_identification/matter/signed/catch_return"


@pytest.mark.parametrize("reader", [
    "radius.py", "starts.py", "work.py", "size_chart.py", "credits.py", "fifth.py", "floor.py",
    "inputs.py",
])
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


def test_inlet_slot_does_not_authorize_a_changed_payload():
    reader = run_path(str(HERE / "credits.py"))
    raw = json.loads(reader["FILE"].read_text(encoding="utf-8"))["4/1477/0/ordinary"]
    reader["read"](4, False, raw)
    entries = bytearray.fromhex(raw["watch"]["1301"])
    i = next(i for i, word in enumerate(entries) if word & 7 >= 3)
    entries[i] ^= 8
    raw["watch"]["1301"] = entries.hex()
    with pytest.raises(AssertionError):
        reader["read"](4, False, raw)


def test_independent_level_reports_must_agree():
    chart = run_path(str(HERE / "size_chart.py"))
    raw = json.loads((HERE / "size_words.json").read_text(encoding="utf-8"))["202"]
    named = {int(u): bytes.fromhex(w) for u, w in raw.items()}
    assert chart["reports"](202, named) == 2
    _, _, _, c, _, _ = chart["gates"](202)[2]
    named[c] += named[c]
    with pytest.raises(AssertionError):
        chart["reports"](202, named)


def test_unchanged_w_and_outlets_do_not_authorize_an_altered_job():
    reader = run_path(str(HERE / "inputs.py"))
    ref = reader["work"]["data"]["1/flight"]
    control = json.loads(reader["FILE"].read_text(encoding="utf-8"))["control"]
    reader["verify_empty"](control, ref)
    control["stages"][1]["32676884"] = "0401"
    with pytest.raises(AssertionError):
        reader["verify_empty"](control, ref)


def test_unexplained_second_issue_is_not_a_source():
    reader = run_path(str(HERE / "inputs.py"))
    _, _, _, front = reader["witnesses"](1)
    probes = list(front.values())
    assert reader["decode"](front, probes) == ()
    probes[1] = (probes[1] + 2) % 3
    with pytest.raises(ValueError):
        reader["decode"](front, probes)
