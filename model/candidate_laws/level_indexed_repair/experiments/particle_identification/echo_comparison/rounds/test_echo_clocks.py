"""Check the complete and bounded comparisons without running the native service."""
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def test_fork_clock():
    run_path(str(HERE / "forks" / "read.py"))["main"]()


def test_pilot_return():
    run_path(str(HERE / "forks" / "pilot" / "read.py"))["audit"]()


def test_uninterrupted_reference():
    run_path(str(HERE / "forks" / "pilot" / "check_free.py"))["audit"]()


def test_shifted_contact_breaks_signed_paths():
    """Rotating the receiving ordinals by one preserves counts but breaks closure."""
    import pytest

    api = run_path(str(HERE / "prompt" / "read.py"))
    drift = run_path(str(HERE / "prompt" / "drift.py"))
    runs = json.loads(decompress((HERE / "prompt" / "962053.json.gz").read_bytes()))
    books = api["Books"](runs[0]["words"])
    row = books.received[146, 151]
    books.received[146, 151] = row[1:] + row[:1]
    with pytest.raises(AssertionError):
        drift["pieces"](books)


def test_joint_intake_requires_two_issues():
    """An empty reader can record two receipts in a row from different intakes."""
    meetings = run_path(str(HERE / "forks" / "records.py"))["meetings"]
    roster = {"0": [[1, 2], []], "1": [[3], [0]], "2": [[3], [0]], "3": [[1, 2], [1, 2]]}
    books = {"0": "0001", "1": "0300", "2": "0300", "3": "030400"}
    assert not list(meetings(roster, books))
    books["3"] += "01"
    assert list(meetings(roster, books)) == [((0, 1, 3), (0, 2, 3))]


def test_echo_orders():
    api = run_path(str(HERE / "affine" / "read.py"))
    for seed in api["CASES"]:
        api["audit"](seed)


def test_separate_counters():
    run_path(str(HERE / "prompt" / "read.py"))["audit"]()


def test_mask_final_tickets():
    """Repeat each prediction without its two arrival positions."""
    api = run_path(str(HERE / "prompt" / "read.py"))
    runs = json.loads(decompress((HERE / "prompt" / "962053.json.gz").read_bytes()))
    w = api["W"]
    books = api["Books"](runs[0]["words"])
    for v in api["PARTNERS"]:
        targets = list(books.calls(v))
        # Remove every arrival from V, even the ones before the call.
        saved = books.received.pop((v, w))
        for i, depth, j, y, k in targets:
            # Remove the last pilot arrival and everything after it.
            arrivals = books.received[y, w]
            books.received[y, w] = arrivals[:k]
            assert (i, depth, j, y, k) in books.calls(v, launch=i)
            books.received[y, w] = arrivals
        books.received[v, w] = saved
