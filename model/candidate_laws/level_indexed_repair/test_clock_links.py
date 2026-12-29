"""Independent checks for hidden dates, inside waits and outside listeners."""

from collections import Counter
from pathlib import Path
import runpy

import pytest

HERE = Path(__file__).parent / "experiments" / "return_comparison" / "listeners"
GAPS = runpy.run_path(str(HERE / "gaps.py"))
WAITS = GAPS["WAITS"]
CIRCUIT = WAITS["CIRCUIT"]
READER = CIRCUIT["READER"]
CONTACTS = GAPS["Contacts"]


def test_outside_arrivals():
    observations = READER["load"]()
    assert len(observations) == 30
    passes = Counter()
    for row in observations:
        for arm in ("blank", "forward", "backward"):
            a = READER["assess"](row, arm)
            assert len(a["spans"]) == 234
            if row["level"] != 2:
                assert max(a["spans"]) == 4 and not any(a["covers"])
            if arm == "blank":
                continue
            passes[row["level"]] += sum(map(all, a["windows"]))
            if row["level"] == 2:
                assert all(map(all, a["windows"][:2]))
                continue
            assert list(CONTACTS(row, arm).outward(a)) == [(0, 0)] * 39
            for k in range(11):
                j = (k + 2) % 3
                assert len({v[j] for v in a["actual"][k:k+3]}) == 1
    assert passes == {2: 28, 3: 48, 4: 96, 202: 48}


def test_clock_selection_and_waits():
    misses = Counter()
    local, returns = Counter(), Counter()
    for row, reports in CIRCUIT["load"]():
        for arm in reports:
            readings, phases = CIRCUIT["score"](row, reports, arm)
            if arm in CIRCUIT["FORECAST"]:
                forecast = CIRCUIT["FORECAST"][arm]
                misses[row["level"]] += sum(v != forecast[k % 3] for k, v in enumerate(readings))
                if row["level"] != 2:
                    assert list(phases) == CIRCUIT["CLOCKS"][arm]
                for links in phases.values():
                    assert links == {(u, v): int(u > v) for u in range(3)
                                     for v in range(3) if u != v}
            elif arm != "both":
                assert not phases
            c = CONTACTS(row, arm)
            assert c.calibrated
            results = c.test()
            assert results["withheld"] == 2
            local[arm] += results["failed"]
            tours = list(c.tours(reports[arm]))
            assert len(tours) == 72
            for duration, forecast, skips, missed, later in tours:
                assert missed == later == 0
                returns[arm] += int(duration != forecast)
    assert +misses == {2: 152}
    assert +local == {"load+": 32, "load-": 564, "hand-": 1800}
    assert +returns == {"load-": 74, "hand-": 712}


@pytest.mark.parametrize("name,n,brackets,unique", [
    ("unaligned", 5872, 181, 3881),
    ("bracket", 5781, 193, 3837),
])
def test_unseen_dates(name, n, brackets, unique):
    distinct = set()
    totals = Counter()
    for row in GAPS["load"](1, name):
        c = CONTACTS(row, "fresh")
        assert len(c.sites) == 24
        for (i, j), messages in c.sent.items():
            if max(i, j) < 12:
                distinct.update((row["level"], row["seed"], t) for k, t in messages if 3 <= k <= 15)
        totals.update(GAPS["score"](c, True))
    assert len(distinct) == unique
    assert totals["tested"] == totals["answered"] == n
    assert totals["wrong"] == 0 and totals["isolated"] == brackets


def test_blind_contact_and_broken_paths():
    c = CONTACTS(GAPS["load"]()[0], "fresh")
    hidden = {0, 1}
    links = list(GAPS["visible"](c, hidden))
    assert not any({u[0], v[0]} == hidden for u, v in links)
    # Force the scored ticket to the wrong receiving group. The answer must stay 17.
    ticket = (2297, 2302, 11)
    assert c.arrival[ticket][0] == 17
    c.arrival[ticket] = (16, 33)
    assert list(GAPS["visible"](c, hidden)) == links
    assert GAPS["predict"](GAPS["chart"](links), 1, 0)[15] == 17
    tree = [(u, v) for u, v in links if {u[0], v[0]} != {0, 5}]
    assert GAPS["predict"](GAPS["chart"](tree), 1, 0).get(15) is None
    a, b, d, e = [(i, 0) for i in range(4)]
    diamond = [(a, b), (a, d), (b, e)]
    GAPS["chart"](diamond + [(d, e)])
    with pytest.raises(ValueError, match="Inconsistent routes"):
        GAPS["chart"](diamond + [(e, d)])
    assert (0, 1) not in GAPS["bracket"]({(0, 0): (a, 0), (0, 2): (a, 6)})
