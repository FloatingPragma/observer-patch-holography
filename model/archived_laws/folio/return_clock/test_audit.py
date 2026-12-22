"""Check the direct-return prediction and the full page hashes."""

import json

import pytest

from model.executable_model.carrier import federation

from . import audit


def test_replay():
    result = audit.receipt()
    assert result == json.loads(audit.FILE.read_text(encoding="utf-8"))
    for arm in ("normal", "reverse"):
        assert result[arm]["violations"] == 0
    assert len(result["pages_sha256"]) == 3 * audit.N


def test_priority_example_from_own_versions():
    # Read the first payments of 0:6 and 4:5 directly from the two pages.
    for reverse, expected in [(False, [15]), (True, [])]:
        pages = audit.release(federation(0), 2, audit.NEW + 18, reverse)
        a = next(r for r in pages[0]["sent"] if r[0] == 6 and r[3] == 15)
        b = next(r for r in pages[4]["sent"] if r[0] == 53 and r[3] == 15)
        assert a[2:] == [2, 15, 53, b[1] - 1, 0]
        assert b[4] == 6
        assert a in pages[4]["received"] and b in pages[0]["received"]
        local = [r[3] for r in pages[0]["sent"] if r[0] == 6 and a[1] < r[1] < b[5]]
        assert local == expected
        assert b[5] == a[1] + len(expected) + 1


def test_missing_receipt_breaks_version_line():
    board = federation(0)
    pages = audit.release(board, 2, audit.NEW + 18)
    pages[4]["received"].remove(
        next(r for r in pages[4]["received"] if r[0] == 6 and r[4] == 53)
    )
    with pytest.raises(ValueError, match="version"):
        audit.lines(pages)
    with pytest.raises(ValueError):
        audit.readings.visits_from_pages(board, pages)
