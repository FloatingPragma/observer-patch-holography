"""Moving appointments on signed ticket books of level-indexed repair."""

from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/clock_crossing/diamond/drift"


def test_relay_records_and_controls():
    run_path(str(HERE / "verify.py"))["check"]()


def test_stationary_arms_and_monitors():
    run_path(str(HERE / "plates.py"))["check"]()


def test_same_event_matchings():
    run_path(str(HERE / "matchings.py"))["check"]()


def test_triangle_minima_and_margins():
    run_path(str(HERE / "bounds.py"))["check"]()


def test_distinguish_torn_ticket_from_false_monitor():
    reader = run_path(str(HERE / "verify.py"))
    data, _ = reader["load"](202)
    key = next(iter(data["names"]))
    row = data["books"][key]
    word = bytearray.fromhex(row[2])
    word[3] ^= 8  # Change the mark on the first receipt, retaining its payer.
    old, row[2] = row[2], word.hex()
    with pytest.raises(AssertionError):
        reader["unpack"](data)
    row[2] = old
    graph, slots = reader["unpack"](data)
    *_, panel = reader["M"]["layout"](reader["D"]["neighbourhood"](graph))
    latest = reader["trace"](slots, panel, [r[2] for r in data["reports"]])
    peer = data["reports"][3][2]
    data["reports"][3][-1][6*len(slots[peer])-1] += 3  # Make the first miss a hit.
    with pytest.raises(AssertionError):
        reader["monitors"](data["reports"], slots, [tuple(r[:2]) for r in data["reports"]], latest)
