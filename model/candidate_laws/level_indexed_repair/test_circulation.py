"""Cross-check the measured reversals and their timing assumptions."""

from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).resolve().parent / "experiments" / "clock_crossing" / "common_source"
RELAY = run_path(str(HERE / "circulation" / "relay.py"))
ANCHORS = run_path(str(HERE / "circulation" / "anchors.py"))
R, F, V = RELAY["R"], RELAY["F"], RELAY["V"]


def test_three_archives():
    assert V["check"]() == 17244
    assert R["check"]() == 35520
    assert RELAY["check"]() == 37872


def test_opening_paths_and_tolerance():
    ANCHORS["check"]()
    # Three alternating payers in one book need not be ordered in the other.
    tickets = [((0, 1, 1), 0), ((1, 0, 1), 1), ((0, 1, 2), 0)]
    peer = [(t, 1-s) for t, s in tickets]
    with pytest.raises(ValueError, match="alternating"):
        ANCHORS["alternating"]([tickets, [peer[1], peer[0], peer[2]]], 0, 1)


@pytest.mark.parametrize("flip", [0, 1])
def test_drop_one_report(flip):
    data = V["load"]()[flip]
    opening, samples = R["train"](data)
    tables, period = F["calibrate"](data, samples)
    for u in F["FIRST"]:
        with pytest.raises(ValueError, match="cycle"):
            F["calibrate"](data, samples, helpers=F["FIRST"]-{u})
        wrong = tables[1].copy()
        wrong[u] = F["apply"](u, samples[1][u], tables, period, [0])
        with pytest.raises(AssertionError):
            F["audit"](data, samples[1], wrong)
    # A missing or corrupt native mark must never count as a successful forecast.
    record = R["load"]()[flip]
    col = record["registers"][0]["columns"][0]
    col[V["D"]["credits"](opening[4])] = 0
    with pytest.raises(AssertionError):
        R["series"](data, record)
    with pytest.raises(ValueError, match="missing reports"):
        V["D"]["decode"](samples[0][4], [0]*98, 0, 0, 99, 93, True)


def test_wrong_slope_on_a_delivered_ticket():
    data = V["load"]()[0]
    _, samples = R["train"](data)
    tables, _ = F["calibrate"](data, samples)
    tables[0][4][0] = 0
    with pytest.raises(AssertionError):
        ANCHORS["lags"](data, samples[0], tables[0])


def test_native_rulers_and_a_false_tie():
    rank = run_path(str(HERE / "survey" / "rank.py"))
    assert rank["check"]() == 38766
    d = rank["load"]()[0]
    d["registers"][0]["columns"][0][-1] += 1
    with pytest.raises(AssertionError):
        rank["score"](d, False, rank["V"]["read"]("forecast"))
    table = {(x, y): int(row[j]) for x, row in zip(rank["X"], rank["TABLE"], strict=True)
             for j, y in enumerate(rank["Y"])}
    table[0, 11] = 3
    with pytest.raises(AssertionError):
        rank["certificate"](table)
