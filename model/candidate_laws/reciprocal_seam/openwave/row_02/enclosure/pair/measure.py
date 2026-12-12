"""Measure the stationary field on a connected pair before and after separation."""

import argparse
from collections import Counter, deque
from itertools import combinations
import json
from pathlib import Path
import subprocess

import sympy as sp

from ...catalogue_balance import listeners as l
from ...coherent_reference import measure as native

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
INDICES = [
    48718073,
    48718076,
    48718075,
    48717994,
    48717996,
    48717993,
    48717881,
    48717884,
    48718087,
    48718005,
]
SITES = [
    1553777120,
    1553777123,
    1553777122,
    1553777041,
    1553777043,
    1553777040,
    1553776928,
    1553776931,
    1553777134,
    1553777052,
]
EDGES = [(j, (j + 1) % 6) for j in range(6)] + [(0, 6), (6, 7), (2, 8), (3, 9)]
ORDER = [7, 9, 2, 8]
D = sp.Matrix([[int(i == a) - int(i == b) for a, b in EDGES] for i in range(10)])
C = sp.Matrix([1] * 6 + [0] * 4)
G = D.T * (D * D.T + sp.ones(10)).inv()
START = [5, 1, 5, 1, 1, 1, 4, 1, 1, 4]


def authenticate(collider):
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    for i, key, tag in zip(INDICES, SITES, START, strict=True):
        x, _, _, _, r, e = get(i)
        assert (x, r[1], e[6]) == (key, 1, native.Q[tag])
    for a, b in EDGES:
        i, j = INDICES[a], INDICES[b]
        _, p, _, rev, r, e = get(i)
        s = p.index(j)
        t = rev[s]
        _, pp, _, back, k, f = get(j)
        assert (pp[t], back[t]) == (i, s)
        assert (r[7] >> s) & (k[7] >> t) & 1 and e[s] == -f[t]
        assert r[s + 4] >> 4 == k[t + 4] >> 4 in (0, 1)
    for a in range(6):
        _, p, _, _, _, _ = get(INDICES[a])
        assert (p.index(INDICES[(a - 1) % 6]) + 2) % 3 == p.index(INDICES[(a + 1) % 6])
    assert get(INDICES[6])[5][3:5] == (1, 0) and get(INDICES[6])[5][7] == 1
    assert get(INDICES[6])[1][1] == INDICES[7]


def price(e):
    return e.dot(e) / 36


def reading(e, stocks):
    # At B=0 the next signed magnetic reading fixes the whole circulating part.
    b = -C.dot(e) / 3
    h = e + C * b / 2
    assert D * h == sp.Matrix([native.Q[t] for t in stocks])
    assert C.dot(h) == 0 and h == G * (D * e)
    assert price(e) == price(h) + b * b / 24
    for a, bp in EDGES:
        x, y = stocks[a], stocks[bp]
        (t,) = native.repair_terms(x, y)
        assert (t.left, t.right, t.flux) == (x, y, 0)
    return dict(
        links=list(map(str, e)),
        B=str(b),
        stocks=stocks.copy(),
        stored=str(price(e)),
        stationary=str(price(h)),
        circulation=str(b * b / 24),
    )


def census(n):
    counts = Counter()
    attained = []
    for left in combinations(range(10), n):
        for suppliers in combinations([i for i in range(10) if i not in left], 3 * n):
            q = sp.Matrix([int(i in suppliers) - 3 * int(i in left) for i in range(10)])
            w = price(G * q)
            counts[w] += 1
            if w == sp.Rational(n, 12):
                attained.append([SITES[x] for x in left])
    return dict(
        placements=sum(counts.values()),
        distinct=len(counts),
        lowest=str(min(counts)),
        next=str(sorted(counts)[1]),
        centres=attained,
    )


def reach(initial, cap):
    todo = deque([(initial, START.copy(), [])])
    seen = {}
    while todo:
        e, labels, history = todo.popleft()
        if price(e) > cap or tuple(e) in seen:
            continue
        row = reading(e, labels)
        seen[tuple(e)] = dict(order=history, stationary=row["stationary"])
        for i, (x, y) in enumerate(EDGES):
            t = native.swap_term(labels[x], labels[y])
            other = labels.copy()
            other[x], other[y] = t.left, t.right
            child = e.copy()
            child[i] += t.flux
            todo.append((child, other, history + [i]))
    return list(seen.values())


def run(collider=None):
    single, pair = census(1), census(2)
    assert (single["placements"], pair["placements"]) == (840, 1260)
    assert pair["centres"] == [[SITES[0], SITES[3]]]
    stocks = START.copy()
    initial = G * sp.Matrix([native.Q[x] for x in START])
    e = initial.copy()
    readings = [reading(e, stocks)]
    for i in ORDER:
        a, b = EDGES[i]
        t = native.swap_term(stocks[a], stocks[b])
        stocks[a], stocks[b] = t.left, t.right
        e[i] += t.flux
        readings.append(reading(e, stocks))
    assert [r["stored"] for r in readings] == [
        "17/72",
        "5/24",
        "17/72",
        "17/72",
        "5/24",
    ]
    assert (
        readings[-1]["stationary"] == pair["lowest"]
        and readings[-1]["circulation"] == "1/24"
    )
    reachable = reach(initial, price(initial))
    assert len(reachable) == 8 and [
        r["order"] for r in reachable if r["stationary"] == pair["lowest"]
    ] == [ORDER]
    for x in (0, 2):
        trial = START.copy()
        trial[x] = 6
        for n, i in enumerate(ORDER, 1):
            a, b = EDGES[i]
            t = native.swap_term(trial[a], trial[b])
            trial[a], trial[b] = t.left, t.right
            assert [native.Q[y] for y in trial] == [
                native.Q[y] for y in readings[n]["stocks"]
            ]
    assert (
        len(list(native.repair_terms(6, 0))) > 1
        and len(list(native.repair_terms(5, 0))) == 1
    )
    instrument = dict(
        sites=SITES,
        edges=[[SITES[x], SITES[y]] for x, y in EDGES],
        face=SITES[:6],
        initial=readings[0]["links"],
        stocks=START,
        order=ORDER,
    )
    if collider:
        authenticate(collider)
        actual = json.loads(
            subprocess.check_output(
                ["node", HERE / "meter.mjs", collider],
                input=json.dumps(instrument).encode(),
            )
        )
        assert actual == [{k: r[k] for k in ("links", "B", "stocks")} for r in readings]
    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        indices=INDICES,
        apparatus=instrument,
        records=readings,
        census=[single, pair],
        reachable=reachable,
        scope="Fresh stationary start. First booking held forward. Three further exchanges are supplied.",
        single_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    assert OUT.read_text() == body
    print("Pair and overlap control verified.")
