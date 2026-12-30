"""Certify the four registered work-bond probabilities without opening any trial."""

from fractions import Fraction
from itertools import permutations
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LIMIT = HERE.parents[4] / "work_range/limit"
EDGES = ((1, 2), (1, 4), (1, 6), (2, 9))
SCALE = 10**12


def neg(x):
    return -x[1], -x[0]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def times(x, y):
    endpoints = [a * b for a in x for b in y]
    return min(endpoints), max(endpoints)


def intersection(x, y):
    lo, hi = max(x[0], y[0]), min(x[1], y[1])
    assert lo <= hi
    return lo, hi


def determinant(matrix):
    # The Leibniz formula evaluated on closed exact rational intervals.
    n = len(matrix)
    total = (0, 0)
    for permutation in permutations(range(n)):
        term = (1, 1)
        inversions = sum(
            a > b for i, a in enumerate(permutation) for b in permutation[i + 1 :]
        )
        for i, j in enumerate(permutation):
            term = times(term, matrix[i][j])
        total = add(total, neg(term) if inversions % 2 else term)
    return total


def work_kernel(panel, unit):
    verify = run_path(str(LIMIT / "read.py"))["certify"]
    doors, _ = verify(panel, unit)
    names, near, barrier = (panel[k] for k in ("names", "near", "barrier"))
    assert set(doors[1]) == {2, 4, 6}
    assert all(doors[u].count(v) == doors[v].count(u) == 1 for u, v in EDGES)
    ids = {u: i for i, u in enumerate(names)}
    columns = {}
    residual = {}
    for u in {u for edge in EDGES for u in edge}:
        z = panel["columns"][str(u)] + [0]
        columns[u] = z
        residual[u] = max(
            abs(3 * z[i] - sum(z[j] for j in row) - unit * (i == ids[u]))
            for i, row in enumerate(near)
        )

    def entry(e, f):
        i, j = (ids[u] for u in e)
        a, b = f
        central = columns[a][i] - columns[a][j] - columns[b][i] + columns[b][j]
        # The certified barrier bounds each Green-column error pointwise.
        error = (residual[a] + residual[b]) * (barrier[i] + barrier[j])
        return Fraction(central - error, unit), Fraction(central + error, unit)

    return [[intersection(entry(e, f), entry(f, e)) for f in EDGES] for e in EDGES]


def forecast():
    read = run_path(str(LIMIT / "read.py"))
    witness = read["load"](LIMIT / "witness.json.gz")
    kernel = work_kernel(witness["levels"]["202"], witness["scale"])
    inclusions = []
    for mask in range(16):
        selected = [i for i in range(4) if mask & (1 << i)]
        minor = [[kernel[i][j] for j in selected] for i in selected]
        inclusions.append(intersection(determinant(minor), (0, 1)))
    patterns = []
    for mask in range(16):
        cell = (0, 0)
        for sup, inclusive in enumerate(inclusions):
            if sup & mask == mask:
                sign = (sup ^ mask).bit_count() % 2
                cell = add(cell, neg(inclusive) if sign else inclusive)
        cell = intersection(cell, (0, 1))
        if mask & 7 == 0:
            # Every spanning tree has at least one incident bond at site 1.
            cell = intersection(cell, (0, 0))
        patterns.append(cell)
    assert sum(x[0] for x in patterns) <= 1 <= sum(x[1] for x in patterns)

    def encode(table):
        boxes = [[floor(lo * SCALE), ceil(hi * SCALE)] for lo, hi in table]
        assert all(
            0 <= lo <= hi <= SCALE and hi - lo <= SCALE // 10**8 for lo, hi in boxes
        )
        return boxes

    return {
        "edges": EDGES,
        "scale": SCALE,
        "patterns": encode(patterns),
        "inclusions": encode(inclusions),
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates the forecast.")
    raw = json.dumps(forecast(), indent=2) + "\n"
    out = HERE / "forecast.json"
    if sys.argv[1:]:
        with out.open("x", encoding="utf-8") as writer:
            writer.write(raw)
    assert out.read_text(encoding="utf-8") == raw
    print("All 16 inclusion and 16 pattern probability intervals verified.")
