"""Forecast the extra marks at 2, separately at 33, 35 and 79."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "passage.py"))
DOSES = (1, 3, 7, 17, 29)


def delay(home, tape):
    """Just this home's book and chart. Keep the door and the launch bit."""
    entries = [x % 16 for x in bytes.fromhex(tape)]
    slot = {33: 4, 35: 4, 79: 3}[home]
    n = entries.count(slot+8)
    if home == 35:
        return n - int(13 in entries)
    return n-1 if n else 0


def estimates(trial):
    return tuple(delay(h, trial["words"].get(str(h), "")) for h in (33, 35, 79))


def return_count(trial):
    word = [x % 8 for x in bytes.fromhex(trial["words"]["2"])]
    launch, stop = word.index(0), word.index(4)
    assert word[:launch] == [3]*7 and launch < stop
    assert word[launch+1:stop] == [3]*(stop-launch-1)
    assert word[stop+1:stop+3] == [1, 3]
    return stop - launch - 1


def timing(panel):
    """Sharp conditional bounds with a free fractional phase for the first return."""
    n = max(panel)
    low, high = Fraction(n-1, n), Fraction(n+1, n)
    assert (low, high) == (Fraction(28, 29), Fraction(30, 29))
    eps = Fraction(1, 10**6)
    for period in (low, low+eps, Fraction(1), high-eps, high):
        left = max(d - k*period for k, d in panel.items())
        right = min(d + 1 - k*period for k, d in panel.items())
        if period in (low, high):
            assert left == right
        else:
            assert left < right
            start = (left+right)/2
            assert all(d < start + k*period < d+1 for k, d in panel.items())


def check():
    LAB["check"]()
    load = LAB["load"]
    raw = load(HERE / "delay.json.gz")
    stops = load(HERE / "passage.json.gz")
    paired = load(HERE / "paired.json.gz")
    _, roster, _, _, _ = LAB["PRE"]["setup"](LAB["PRE"]["KEY"], 3, 96)
    for h, slot in ((33, 4), (35, 4), (79, 3)):
        assert roster[h][1][slot-3] == 52
    assert roster[35][1][2] == 56 and roster[33][1][0] == 16 and roster[33][0][2] == 54

    assert raw.keys() == stops.keys()
    # Read each exposure before consulting the treatment and the matched stop.
    answers = {k: {n: estimates(v) for n, v in row.items() if n != "prep"}
               for k, row in raw.items()}
    _, order = LAB["PAIR"]["PLAN"]["passages"]()
    counts = Counter()
    for i, buyers in enumerate(order):
        key = "/".join(map(str, buyers))
        row = raw[key]
        baseline = stops[key]["7"]
        assert row["prep"] == stops[key]["prep"]
        assert estimates(baseline) == (0, 0, 0)
        doses = DOSES if key == "77" else [DOSES[i % len(DOSES)]]
        assert set(row) == {"prep", *map(str, doses)}
        for dose in doses:
            trial = row[str(dose)]
            extra = return_count(trial) - return_count(baseline)
            assert answers[key][str(dose)] == (extra,)*3
            assert extra == (dose if baseline["turns"] < 48 else 0)
            assert trial["turns"] == baseline["turns"] + extra and trial["refund"] == 0
            assert trial["answer"] == paired[key]["answer"]
            books = LAB["remove"](trial["words"], roster, trial["turns"])
            assert books == paired[key]["free"]
            assert LAB["listen"](trial["words"])[1:] == LAB["listen"](baseline["words"])[1:]
            counts[extra] += 1
    assert counts == {0: 53, 1: 55, 3: 55, 7: 52, 17: 53, 29: 53}
    keep = stops["77"]["continue"]
    assert estimates(keep) == (14, 14, 14)
    panel = {0: return_count(stops["77"]["7"]), 14: return_count(keep)}
    panel.update({k: return_count(raw["77"][str(k)]) for k in DOSES})
    timing(panel)
    print("Additional return marks", counts, "at 77", panel)
    return counts


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
