"""Regression tests for the two door readings and for independent pair tracking."""

import gzip
import json
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/collective_current/two_remaining"


def read_book(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def test_blind_counts():
    audit = run_path(str(HERE / "read.py"))["audit"]
    for held, issues, meetings in [(False, 2021, 1), (True, 1537, 2)]:
        scores = audit(held)
        assert scores["issues"] == issues
        assert scores["receipts"] == issues - 24
        assert scores["meetings"] == meetings
        assert scores["compared"] == 40020


def test_small_edge_cut_makes_two_locations_ambiguous():
    decoder = run_path(str(HERE / "read.py"))
    # On a graph with a two-edge cut, one grant at each exit can
    # disappear in whole turns. Verify an explicit legal issue order.
    near = {0: [2, 3, -1], 1: [3, 2, -1], 2: [3, 1, 0], 3: [2, 0, 1]}
    stock, count = [2, 2, 1, 1, 0], [0] * 4
    for u in (0, 2, 3, 2, 1, 3, 0, 3, 1, 2, 0, 1):
        assert stock[u] > 1
        stock[u] -= 1
        stock[near[u][count[u]]] += 1
        count[u] += 1
    assert stock == [1, 1, 1, 1, 2] and count == [3] * 4
    with pytest.raises(ValueError, match="cut"):
        decoder["certify"](near)
    # Just one worker with three collector doors passes the check.
    decoder["certify"]({0: [-1, -1, -1]})
    assert decoder["recover"]({0: [-1, -1, -1]}, "1", "0") == ({0: 2}, {0: 2})


def test_retrospective_windows():
    audit = run_path(str(HERE / "meetings.py"))["audit"]
    for held, expected in [(False, [309, 16, 5, 22478]), (True, [376, 14, 1, 11334])]:
        rows = audit(held)
        assert [sum(r[k] for r in rows) for k in ("windows", "with_pair", "returns", "entries")] == expected


def test_prospective_books_and_independent_arms():
    live = run_path(str(HERE / "live.py"))
    data = read_book("live.json.gz")
    first, second = live["audit"](data)
    for result, entries, meetings, repeat, span in (
        (first, 47544, 30, 3, (4, 12)), (second, 220920, 29, 6, (6, 24))
    ):
        assert result["runs"] == 64
        assert result["entries"] == entries
        assert result["meetings"] == meetings
        assert result["repeated"] == repeat
        assert (result["min_span"], result["max_span"]) == span
    assert first["same_first"] + second["same_first"] == 9
    assert first["false"] + second["false"] == 30
    assert first["neither"] + second["neither"] == 55


def test_held_clock_cannot_change_after_forecast():
    live = run_path(str(HERE / "live.py"))
    one = read_book("live.json.gz")["1"]
    near = {int(u): r for u, r in one["near"].items()}
    row = one["rows"]["2942"]
    assert live["frozen"](live["predict"](near, row)) == row["forecast"]
    row["clocks"][sorted(near).index(67)] += 1
    assert live["frozen"](live["predict"](near, row)) != row["forecast"]


def test_notebook_payload_and_return_interval():
    reader = run_path(str(HERE / "interval.py"))
    early, counted = reader["report"]()
    assert dict(counted) == {1: 1, 2: 15}
    one = read_book("live.json.gz")["1"]
    near = {int(u): r for u, r in one["near"].items()}
    words = early["1/2942"]
    changed = bytearray.fromhex(words["67"])
    assert changed[0] & 7 >= 3
    changed[0] ^= 8
    words["67"] = changed.hex()
    with pytest.raises(AssertionError):
        reader["calibrate"](near, True, words)
