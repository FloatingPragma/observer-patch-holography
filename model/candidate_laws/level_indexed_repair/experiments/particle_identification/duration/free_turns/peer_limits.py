"""Sharpness witnesses for the interval at 52, with no simulator times."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

L = run_path(str(Path(__file__).with_name("peer_scale_read.py")))
P, B, Z, X, Y, R = (L[k] for k in ("P", "B", "Z", "X", "Y", "R"))


def minus(a, b):
    # Value at W = 8, slope in W. Check every W >= 8, with both signs separately.
    return a[0]-b[0], a[1]-b[1]


def later(a, b):
    value, slope = minus(a, b)
    assert value > 0 and slope >= 0


def dates(chart, books, edges, after, seen):
    ranks = P["ranks"](chart, books, edges, after=after)
    for sign in (-1, 1):
        times = {}
        # An inequality from a receipt to each later issue's destination
        # leaves space to insert the ordered issues. No issue date is fixed.
        waits = list(after)
        for key, raw in books.items():
            u, previous, issued = int(key), None, False
            counts = Counter()
            for op in bytes.fromhex(raw):
                pair = (u, chart[u][0][op]) if op < 3 else (chart[u][1][op-3], u)
                counts[pair] += 1
                event = (*pair, counts[pair])
                if previous is not None:
                    waits.append((previous, event))
                if op < 3:
                    issued = True
                    continue
                shift = sign*(1-2*issued) if u == 52 else 0
                k = ranks[event]
                times[event] = 8*k + op-3 + 4*shift, k + shift
                previous = event
        for a, b in waits:
            # A drain has no registered receipt or upper bound on delivery.
            if b in times:
                later(times[b], times[a])
            else:
                assert b[1] == 6452
        for a, b, label, _ in edges:
            delay = minus(times[b], times[a])
            assert seen.setdefault((sign, label), delay) == delay
        yield sign, times


def check():
    chart, area, _, _, records, _ = Z["inputs"]()
    cases = {k: P["new_cases"](chart, k, pin) for k, pin in L["PINS"].items()}
    cases["weight"] = P["new_cases"](chart, "weight", L["W"]["WEIGHT"])
    seen = {}
    short = P["new_cases"](chart, "step", B["PINS"]["step"])
    training = records["67"] | short
    assert len(training) == 64
    for name, row in training.items():
        mark = (0, 7, 1) if name.endswith("/early") else (5, 12, 1)
        after = [(mark, (16, h, 1)) for h in chart[16][0]]
        books = row["books"]
        edges = B["histories"](chart, books, area - {3}, after=after)
        list(dates(chart, books, edges, after, seen))
    for group, rows in cases.items():
        for name, row in rows.items():
            after = []
            if group == "limit" and name.endswith("/ordered"):
                after = [(Y, R)] if name == "short/ordered" else [(R, X)]
            elif group == "first_mark":
                after = [(X, R)]
            books = row["books"]
            edges = B["histories"](chart, books, set(map(int, books)), after=after)
            for sign, times in dates(chart, books, edges, after, seen):
                if group == "carrier" or (group == "weight" and name == "7"):
                    n = 13 if group == "carrier" else 1
                    assert minus(times[Y], times[X]) == (16*n+2-8*sign, 2*n-2*sign)
    print("Both endpoint limits preserve all strict orders and repeatable passage delays.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
