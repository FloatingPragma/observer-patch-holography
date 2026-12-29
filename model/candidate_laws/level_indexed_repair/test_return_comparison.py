"""Audit the local periods, remote forecasts, failed controls and fresh cuts."""

from copy import deepcopy
from pathlib import Path
import runpy

import pytest

HERE = Path(__file__).parent / "experiments" / "return_comparison"
READ = runpy.run_path(str(HERE / "read.py"))
MATCH = runpy.run_path(str(HERE / "match.py"))
TRANSFER = runpy.run_path(str(HERE / "transfer.py"))
LOAD = READ["load"]


def test_forecasts():
    limits, comparisons = READ["verify"](
        LOAD("books"), LOAD("reports"), LOAD("sign"), LOAD("joint")
    )
    assert comparisons == 324
    assert list(limits.values()) == [28, 37, 26, 46, 53, 55, 58, 56, 62]


def test_clocks_need_both_stations():
    row = LOAD("books")[0]
    pair = LOAD("reports")[0]
    pair["forward"] = deepcopy(pair["blank"])
    with pytest.raises(AssertionError):
        READ["compare"](row, pair)
    joint = LOAD("joint")[0]
    joint["both"] = joint["backward"]
    with pytest.raises(AssertionError):
        READ["encounter"](row, joint)
    trial = LOAD("sign")[0]
    trial["ledger"][0]["changes"]["forward"][0][-1] = 1
    with pytest.raises(AssertionError):
        READ["sign_and_work"](row, trial)
    books = [bytes.fromhex(w) for w in row["arms"]["blank"]]
    books[0] = books[0][1:]
    with pytest.raises(AssertionError):
        READ["match"](row, books)


def test_tickets_constrain_the_circuit():
    for row in LOAD("rings"):
        assert MATCH["traverse"](row, row["sign"])[0] == 2
    for row in LOAD("books"):
        for arm in ("forward", "backward"):
            candidate = dict(row, books=row["arms"][arm])
            assert MATCH["traverse"](candidate, arm)[0] >= 56
        for arm in ("load+", "hand+", "load-", "hand-"):
            candidate = dict(row, books=row["arms"][arm])
            for which in ("forward", "backward"):
                assert MATCH["traverse"](candidate, which)[0] <= 5


def test_shared_recurrence():
    score = TRANSFER["score"]
    old, fresh = LOAD("rings"), LOAD("fresh")
    assert [score(row, 6)[0] for row in old] == [
        (6618, 5602, 6109), (0, 0, 0), (6901, 5746, 6568)
    ]
    assert [score(row, 6)[0] for row in fresh] == [(0, 0, 0)] * 6
    assert [score(row, 2)[0] for row in fresh] == [
        (7, 0, 7), (488, 259, 452), (42, 6, 34),
        (743, 664, 726), (176, 88, 167), (45, 0, 39)
    ]
