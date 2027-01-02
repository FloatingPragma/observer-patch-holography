"""Predict all six catcher contributions from a connected panel and one crossed pair."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1] / "single_parent_preparation/pair_totals"
SOURCE = run_path(str(HERE / "read.py"))
TRAIN = ((0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (0, 5))


def infer(t):
    a, b, c, *leaves = (t[e] for e in TRAIN)
    twice = a + b - c
    assert twice % 2 == 0
    x = twice // 2
    return [x, a - x, b - x, *[v - x for v in leaves]]


def check():
    chosen, _ = SOURCE["check"]()
    read = SOURCE["PREP"]["load"]
    offers = read(HERE / "offers.json.gz")
    other = read(HERE / "alternatives.json.gz")
    compared = Counter()
    for mode, trial in enumerate(offers):
        rows = trial["rows"]
        for panel, seats in SOURCE["PANELS"].items():
            paid = {}
            for edge, key in chosen.items():
                status, _ = rows[key]["2"]["jobs"][panel]
                paid[edge] = {i for i, s in zip(seats, status, strict=True) if not s}
            totals = {e: len(paid[e]) for e in TRAIN}
            # Use two disjoint solo runs to supply the separated ends of edge 01.
            key = chosen[0, 1]
            purchases = [rows[key]["1"]["jobs"]["all"], other[mode][key]["all"]]
            statuses = [
                tuple(int(row[i] == 0 and i in seats) for i in (0, 1))
                for row, _ in purchases
            ]
            totals[0, 1] = sum(x + y for x, y in statuses)
            out = infer(totals)
            for e in chosen:
                assert all(int(i in paid[e]) == out[i] for i in e)
                if e not in TRAIN or e == (0, 1):
                    assert sum(out[i] for i in e) == len(paid[e])
                    compared["remaining pair totals"] += 1
            assert sorted(statuses) == sorted([(out[0], 0), (0, out[1])])
            if panel == "all":
                assert Counter(x + y for x, _ in statuses for _, y in statuses) == {
                    0: 1,
                    1: 2,
                    2: 1,
                }
                assert all(x + y == 1 for x, y in statuses)
            compared["panels"] += 1
    assert compared == {"panels": 6, "remaining pair totals": 60}
    # If only pair totals are measured, half-integral endpoints evade every pair.
    for a, b in [(1, 3), (3, 1)]:
        assert a + b == 4
    assert {a + b for a in (1, 3) for b in (1, 3)} == {2, 4, 6}
    print(compared, "Crossed single-release totals 0,1,1,2 instead of 1,1")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
