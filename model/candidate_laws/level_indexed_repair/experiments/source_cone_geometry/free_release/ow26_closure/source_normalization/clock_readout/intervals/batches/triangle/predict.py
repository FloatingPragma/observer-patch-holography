"""Forecast new one- and two-site measurements before opening the response books."""

from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "books.py"))
READ = LAB["READER"]
W, C = LAB["W"], LAB["C"]
# Menu fixed by the three signed histories. Use 8's last report within the batch.
FIRST, SECOND = "0", "donor 1 plus "
LABELS = {5: FIRST, 2: SECOND}


def prepared(chart, report):
    # Reconstruct the two known openings from the calibration transactions.
    key = LABELS[report]
    filled, advance = ({7}, 0) if key == FIRST else ({25}, 1)
    held, cursor, _, _ = READ["pulse"](chart, filled, advance)
    for _ in range(27):
        READ["admission"](chart, held, cursor, W)
    return held, cursor


def route(chart, opening, *sites):
    held, cursor = opening[0].copy(), opening[1].copy()
    issued = []
    for u in sites:
        issued.extend(READ["admission"](chart, held, cursor, u))
    return issued


def entries(flow):
    return sorted((u, v, n) for (u, v), n in flow.items())


def study():
    chart = READ["calibration"]()
    openings = {r: prepared(chart, r) for r in LABELS}
    (a, x), (b, y) = openings.values()
    assert a == b and {u for u in a if (x[u]-y[u]) % 3} == {2}
    assert [chart[2][1][q[2] % 3] for q in (x, y)] == [7, C]
    active = sorted(u for u in a if a[u])
    assert len(chart) == 319 and len(active) == 79
    singles = {(r, u): route(chart, op, u) for r, op in openings.items() for u in chart}
    pairs = {}
    for r, op in openings.items():
        for u, v in combinations_with_replacement(active, 2):
            flow = Counter(route(chart, op, u, v))
            assert flow == Counter(route(chart, op, v, u))
            pairs[r, u, v] = flow
    return singles, pairs


def check(singles, pairs):
    sites = {u for r, u in singles}
    changed = {u for u in sites if singles[5, u] != singles[2, u]}
    assert changed == {0, 2, 7, 12, 25}
    assert all(2 in {x for x, _ in singles[5, u]} for u in changed)
    assert all(2 not in {x for x, _ in singles[5, u]} for u in sites-changed)
    assert {r: sum(len(singles[r, u]) for u in sites) for r in LABELS} == {
        5: 455, 2: 455}
    totals, failures, split = Counter(), Counter(), Counter()
    for (r, u, v), flow in pairs.items():
        totals[r] += flow.total()
        if flow != Counter(singles[r, u]) + Counter(singles[r, v]):
            failures[r] += 1
        if r == 5 and flow != pairs[2, u, v]:
            split[int(u in changed) + int(v in changed)] += 1
    assert totals == {5: 37828, 2: 37955}
    assert failures == {5: 479, 2: 484}
    assert split == {0: 26, 1: 370, 2: 15}
    payload = ([(r, u, singles[r, u]) for r, u in sorted(singles)],
               [(r, u, v, entries(pairs[r, u, v])) for r, u, v in sorted(pairs)])
    return sha256(LAB["PEER"]["encode"](payload)).hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(*study()))
