"""Exact realizations for the 407 named delay comparisons under pulse hypotheses.

Run in this directory. The JSON dates use lexicographic
(worker, lifetime receipt) order on row endpoints, pulse receipts and references.
W is a nondecreasing limit. All other assignments are strictly extendible.
"""

import csv
import json
from collections import defaultdict
from fractions import Fraction as F
from graphlib import TopologicalSorter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DRIFT = HERE.parent
REPLAY = run_path(str(DRIFT / "check.py"))
BOOK = REPLAY["BOOK"]


def check(key, words, row, rows, cases, joined):
    pred, _, rc, edges = BOOK["TEST"]["register"]((words, row))
    pairs = set(edges)
    pulses = {}
    marks = set()
    for w, v in [(131, 170), (170, 135)]:
        n = row["start"][str(w)][0]
        pulses[w] = []
        for i, (credit, src) in enumerate(words[w]):
            if credit:
                n += 1
                if src == v:
                    assert rc[w, n] == (w, i)
                    pulses[w].append(n)
                    marks.add((w, n))
    r0, r1 = (54, 56) if key.endswith("-31") else (24, 28)
    marks.update(((131, r0), (131, r1)))
    for u, v, m, n, p, q in rows:
        for x, y in ((m, p), (n, q)):
            assert (rc[u, x], rc[v, y]) in pairs
            marks.update(((u, x), (v, y)))
    if key.endswith("/0-31"):
        assert pulses[131][:9] == [28, 31, 35, 38, 42, 46, 49, 52, 56]
        assert [pulses[170][j - 1] for j in (2, 4, 10)] == [19, 25, 40]
        assert all(
            (170, 131, m, 43, p, 56) in rows for m, p in ((19, 28), (25, 35), (40, 52))
        )
        assert {"W", "S", "A", "B"} == cases.keys()
    elif key.endswith("/12-31"):
        assert {"W", "S", "A", "B", "Exact"} == cases.keys()
    else:
        assert {"W", "S", "A"} == cases.keys()
    top = list(TopologicalSorter(pred).static_order())
    for mode, ts in cases.items():
        assert all(type(t) is int and t >= 0 for t in ts)
        t = dict(zip(sorted(marks), ts, strict=True))
        fixed = {rc[x]: v for x, v in t.items()}
        assert len(fixed) == len(t)
        if key.endswith("-31") and mode in ("W", "S"):
            joint, common = joined[key[0], mode]

            def relabel(x):
                return x if x[0] in (131, 170) else (key, *x)

            for y, old in pred.items():
                joint[relabel(y)].update(map(relabel, old))
            for y, date in fixed.items():
                assert common.setdefault(relabel(y), date) == date
        if mode == "W":
            actual = {}
            for y in top:
                earliest = max((actual[x] for x in pred[y]), default=0)
                actual[y] = fixed.get(y, earliest)
                assert actual[y] >= earliest
            assert fixed.keys() <= actual.keys()
            assert all(actual[x] <= actual[y] for x, y in edges)
        else:
            REPLAY["extend"](pred, fixed)
        ref = t[131, r1] - t[131, r0]
        assert ref > 0
        p, q = ([t[w, i] for i in pulses[w]] for w in (131, 170))
        P, Q = p[1] - p[0], q[1] - q[0]
        if mode != "B":
            assert P > 0 and all(x == p[0] + i * P for i, x in enumerate(p))
        if mode != "A":
            assert Q > 0 and all(x == q[0] + i * Q for i, x in enumerate(q))
        if mode in ("W", "S"):
            target = (F(8, 7), F(10, 7)) if mode == "W" else (F(7, 6), F(11, 9))
            assert (F(P, Q), F(p[0] - q[0], Q)) == target
        errs = [
            abs((t[v, b] - t[v, a]) - (t[u, d] - t[u, c])) for u, v, c, d, a, b in rows
        ]
        assert F(max(errs), ref) <= {"W": F(1, 8), "S": F(1, 5)}.get(mode, 0)
        if mode == "W" and key.endswith("/0-31"):
            assert P == ref == max(errs) * 8
        if mode == "A" and key.endswith("/0-31"):
            assert 2 * (t[170, 40] - t[170, 25]) == 5 * (t[170, 25] - t[170, 19])
    print(key, len(rows), "rows", len(pred), "events", ",".join(cases), flush=True)


def main():
    named = (DRIFT / "comparisons.csv").read_bytes()
    assert (
        sha256(named).hexdigest()
        == "3f90136feaf5169dd1df0c1264ddba5252bbdab4517a8f919921701db25f34cd"
    )
    comps = defaultdict(list)
    for key, *rest in list(csv.reader(named.decode().splitlines()))[1:]:
        comps[key].append(tuple(map(int, rest[:-1])))
    assert sum(map(len, comps.values())) == 407
    cert = json.loads((HERE / "shared.json").read_bytes())
    joined = defaultdict(lambda: (defaultdict(set), {}))
    same = {}
    for label, words, row, _ in BOOK["CHAIN"]["NEXT"]["records"]():
        key = label.removeprefix("plain/")
        if key in comps:
            if key.endswith("-31"):
                _, m, n = BOOK["MEET"][key]
                pair = (words[131], words[170], m, n)
                assert same.setdefault(key[0], pair) == pair
            check(key, words, row, comps.pop(key), cert["C/" + key[2:]], joined)
            if not comps:
                break
    assert not comps and len(joined) == 4
    for (arm, mode), (pred, dates) in joined.items():
        if mode == "S":
            REPLAY["extend"](pred, dates)
        else:
            actual = {}
            for y in TopologicalSorter(pred).static_order():
                earliest = max((actual[x] for x in pred[y]), default=0)
                actual[y] = dates.get(y, earliest)
                assert actual[y] >= earliest
            assert dates.keys() <= actual.keys()
        print(arm, mode, "joined orders", len(pred), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
