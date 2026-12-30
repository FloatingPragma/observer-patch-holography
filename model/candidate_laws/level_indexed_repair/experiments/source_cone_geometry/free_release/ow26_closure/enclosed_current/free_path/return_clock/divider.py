"""What can station 2 tell before the clock stops?"""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
load = LAB["load"]
KEY = "202/2026"


def strongest():
    # Select from the first experiment, without reading the slower clocks.
    panels = load(HERE / "forecasts.json.gz")
    pairs = []
    for key, rows in panels.items():
        for (one, x), (two, y) in combinations(rows.items(), 2):
            s, q, b = map(int, one.split("/"))
            t, r, c = map(int, two.split("/"))
            if (q, b) != (r, c) or s == t:
                continue
            for h in x.keys() & y.keys():
                k, d = x[h]
                j, e = y[h]
                if k == j:
                    pairs.append((abs(d-e), key, b, int(h), k, q, min(s,t), max(s,t)))
    assert len(pairs) == 7
    assert max(pairs) == (42, KEY, 2, 2, 1, 96, 3, 7)
    assert sum(p[0] == 42 for p in pairs) == 1


def count_at_two(word):
    """Stop at the first return from 9. The source and motor are unknown."""
    opened = False
    count = 0
    for op in word:
        if not opened and op == 0:
            opened = True
        elif opened and op == 4:
            return count
        else:
            assert op == 3
            if opened:
                count += 1
    raise ValueError("No complete 2 to 9 and back reading")


def check():
    strongest()
    tickets = LAB["LAB"]["P"]["tickets"]
    raw = load(HERE / "divider.json.gz")
    original = load(HERE.parent.parent / "books.json.gz")[KEY]
    trials = load(HERE.parent / "held.json.gz")[KEY]
    training = load(HERE.parent / "training.json.gz")[KEY]
    roster = {int(u): w for u, w in training["roster"].items()}
    assert roster[2] == [[9, 11, 1], [1, 9, 11]]
    sink = original["sink"]
    readings = Counter()
    summaries = {}
    assert len(raw) == 24
    for source in (3, 7):
        baseline = trials[f"{source}/96/2"]
        assert baseline["2"] == "000401"
        for motor in (1, 4, 6):
            control = raw[f"{source}/{motor}/0"]
            assert tickets(control, roster, sink)[1][motor] == 300
            dial = bytes.fromhex(control["1"])
            slots = [j for j, op in enumerate(dial) if op == 0]
            assert bytes.fromhex(control["2"]) == bytes([3])*len(slots)
            if motor == 1:
                assert len(slots) == 100
            else:
                channel = roster[1][1].index(motor)+3
                assert len(dial) == 200 and dial[::2] == bytes([channel])*100
                assert all(op < 3 for op in dial[1::2])
                assert len(slots) in (33, 34)
                assert all(dial[a:b].count(channel) == 3 for a, b in zip(slots, slots[1:]))
            summaries[source, motor] = len(slots)
            for trigger in (2, 7, 13):
                pages = raw[f"{source}/{motor}/{trigger}"]
                tape = bytes.fromhex(pages["2"])
                # Complete control lengths differ across sources. Give the
                # reader only the three-door record through the first return.
                prefix = tape[:tape.index(4)+1]
                assert prefix[:trigger] == bytes([3])*trigger
                assert prefix[trigger] == 0
                value = count_at_two(prefix)
                assert count_at_two(tape) == value
                tickets(pages, roster, sink)
                assert set(pages) == set(control) | set(baseline)
                assert set(control) & set(baseline) == {"2"}
                for h, book in pages.items():
                    if h == "2":
                        assert tape.index(0) == trigger
                        assert tape.replace(bytes([3]), b"").hex() == baseline[h]
                        assert tape.count(3) == len(slots)
                    else:
                        assert book == (control[h] if h in control else baseline[h])
                readings[source, motor, value] += 1
    assert readings == {(s, m, n): 3 for s, d, slow in ((3, 43, 14), (7, 1, 0))
                        for m, n in ((1, d), (4, slow), (6, slow))}
    print("Source, motor and elapsed marks", readings)
    print("Full control lengths", summaries)
    return readings


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
