"""Check the echo forecast against two separate clock banks without using visit numbers."""

import json
from pathlib import Path

import numpy as np

from .. import clocks
from . import read

CLOCK_ERROR = np.sqrt(np.log(2*2400/.005)/(2*clocks.COPIES))+1e-9


def date(k, histograms):
    answers = []
    for mark, row in zip((0, 5), histograms, strict=True):
        assert len(row) == 3*k+1 and min(row) >= 0 and sum(row) == clocks.COPIES
        diff = abs(clocks.calibration(k, mark)-np.array(row)/clocks.COPIES)
        dates = np.flatnonzero((diff.max(axis=-1) <= CLOCK_ERROR).any(axis=0))
        assert len(dates) == 1
        answers.append(int(dates[0]))
    assert answers[0] == answers[1]
    return answers[0]


def windows(bank):
    d = read.first(bank["scan"])
    assert d is not None
    assert not read.fringe(bank["copied"]).resolved
    assert len(bank["changes"]) == d-1
    inputs = {"sign": bank["scan"][d-1], "absorbed": bank["absorbed"], "active": bank["active"]}
    for name, row in inputs.items():
        a = read.fringe(row, absorb=name == "absorbed")
        assert a.resolved
        bounds = []
        for change in bank["changes"]:
            b = read.fringe(change[name], absorb=name == "absorbed")
            assert b.resolved
            intervals = read.infer(a, b, change["links"])
            assert len(intervals) == 1
            bounds.append(intervals[0])
        yield name, np.array(bounds)


def audit(data):
    assert data["trials"] == read.N and data["clocks"] == clocks.COPIES
    banks = marginals = neutral = 0
    measurements = []
    for run in data["runs"]:
        # Determine all phase intervals before comparing to either location histogram.
        reports = [dict(windows(b)) for b in run["banks"]]
        for b in run["banks"]:
            banks += len(b["scan"])+3+3*len(b["changes"])
        dates = []
        for out, back in run["clocks"]:
            marginals += 4*(3*run["k"]+1)
            dates.append(date(run["k"], back)-date(run["k"], out))
        for report in reports:
            for name, bounds in report.items():
                lo, hi = bounds.T
                if np.all(lo == 0) and np.all(hi == 90):
                    neutral += len(lo)
                    continue
                true = np.array(dates[1:])
                assert len(true) == len(lo)
                if name == "active":
                    assert np.all(hi < true)
                    assert np.all((lo <= true/3) & (true/3 <= hi))
                else:
                    assert np.all((lo <= true) & (true <= hi))
                    assert np.all((true-1 < lo) & (hi < true+1))
                    # Periodicity predicts the source interval as second cut plus last cut.
                    full = bounds[0]+bounds[-1]
                    assert dates[0]-1 < full[0] <= dates[0] <= full[1] < dates[0]+1
                mid = (lo+hi)/2
                measurements.append((run["k"], name, len(true), max((hi-lo)/2),
                                     max(abs(mid-true)), abs(mid[0]+mid[-1]-dates[0])))
    assert banks <= read.MAX_BANKS and marginals <= 2400
    return banks, marginals, neutral, measurements


if __name__ == "__main__":
    results = json.loads(Path(__file__).with_name("counts.json").read_bytes())
    totals, questions, tied, rows = audit(results)
    print("Banks, clock marginals, neutral intervals", totals, questions, tied)
    for length in (2, 3):
        for instrument in ("sign", "absorbed", "active"):
            items = np.array([r[2:] for r in rows if r[:2] == (length, instrument)])
            print(length, instrument, len(items), int(items[:, 0].sum()), items[:, 1:].max(axis=0))
