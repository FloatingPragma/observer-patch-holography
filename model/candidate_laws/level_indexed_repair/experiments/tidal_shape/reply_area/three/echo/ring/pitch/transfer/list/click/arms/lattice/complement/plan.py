"""Preparation and two local grant lists for one complete measurement step."""

from collections import Counter
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "extend.py"))
L = E["L"]
C = L["C"]
P = L["P"]
IDS = E["IDS"]
READ = ((8, 21),) * 13
TEST = tuple(product(IDS, repeat=2))
DRIVE = READ + TEST
PULSES = tuple(g for i, j in DRIVE for g in ((i,), tuple(v for v in IDS if v != j))) + (
    (8,),
)
TURNS = 64 * (len(PULSES) + 1)
# The earlier reader and simulator use the same funded duration.
for f in (P["simulate"], C["payer"]):
    f.__globals__["TURNS"] = TURNS
P["TURNS"] = TURNS
P["BUDGET"] = 3 * TURNS + 3
P["simulate"].__globals__["BUDGET"] = P["BUDGET"]


def openings():
    reps = {}
    for size in range(6):
        for plan in combinations_with_replacement(IDS, size):
            k = C["label"]((2, 6), plan)
            reps.setdefault(k, plan)
    assert len(reps) == 80
    return reps


def due(pulses):
    counts = Counter()
    table = {u: [] for u in P["IDS"]}
    for j, g in enumerate(pulses, 1):
        for u in g:
            i = IDS.index(u)
            shift = (
                sum(E["K"][(i - r) % 6] * counts[v] for r, v in enumerate(IDS)) // 40
            )
            table[u].append(64 * j if u in (8, 23) else 48 * j + shift)
        counts.update(g)
    return table


P["simulate"].__globals__["thresholds"] = due
assert P["triggers"].__globals__["thresholds"] is due


def readings(b):
    a, z = (C["payer"](b[i], f) for i, f in ((0, 0), (7, 1)))
    answer = []
    for j in range(1 + len(PULSES)):
        t = 24 + 64 * j
        x, y = a[t : t + 20], z[t : t + 20]
        for w in (x, y):
            assert w == 5 * w[:4] and sum(w) == 10
        answer.append(int(x[:2] == x[2:4]) + 2 * int(y[:2] == y[2:4]))
    return tuple(answer)
