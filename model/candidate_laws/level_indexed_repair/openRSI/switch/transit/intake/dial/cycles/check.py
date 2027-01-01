"""Compare all local intake intervals from a single list of short circuit costs."""

import json
import sys
from math import lcm
from fractions import Fraction as F
from collections import defaultdict, Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIAL = HERE.parent
S = run_path(str(DIAL / "launch.py"))
add, red = S["add"], S["reduce_row"]


def extract(panel):
    pred, succ, rc, edges, cold = S["EDGE"]["expanded"](panel)
    base = {}
    path, root = S["CLOSE"]["forest"](edges, base)
    assert (
        set(path) == set(rc.values())
        and len(root) == len(rc)
        and len(set(root.values())) == 1
    )
    directed = sorted({(a[0], b[0]) for a, b in edges})
    observers = sorted({v for v, k in rc})
    assert len(directed) == 520 and len(observers) == 207
    groups = defaultdict(list)
    for v, k in sorted(rc):
        groups[v].append(k)
    gaps = {
        (v, i, j): add(path[rc[v, j]], path[rc[v, i]], -1)
        for v, ids in groups.items()
        for i, j in pairwise(ids)
    }
    assert all(sum(x.values()) > 0 for x in gaps.values())
    return base, directed, gaps, (pred, succ, edges, path, root)


def pivots(basis, candidates):
    chosen = []
    for key, row in candidates.items():
        if red(row, basis, True):
            chosen.append(key)
    return chosen


def rounds(d):
    return {(v, u): {(v, u): 1, (u, v): 1} for v, u in d if v < u and (u, v) in d}


def loops(d, cap):
    adj = defaultdict(list)
    for a, b in d:
        adj[a].append(b)

    def visit(path):
        for v in adj[path[-1]]:
            if v == path[0]:
                if len(path) > 2:
                    yield path
            elif v > path[0] and v not in path and len(path) < cap:
                yield from visit(path + (v,))

    return {
        p: dict.fromkeys(pairwise(p + (p[0],)), 1)
        for s in sorted(adj)
        for p in visit((s,))
    }


def value(row, shift):
    return sum(v * shift.get(k, 0) for k, v in row.items())


def challenge(basis, d, keys, tests):
    for e in d:
        if e in basis:
            continue
        shift = {e: 1}
        for p in sorted(basis):
            shift[p] = -F(value(basis[p], shift), basis[p][p])
        if any(value(row, shift) for row in keys.values()):
            assert all(x.denominator == 1 for x in shift.values())
            shift = {k: int(v) for k, v in shift.items() if v}
            S["CLOSE"]["fit"](*tests, shift)
            return shift


def maximize(X, Y, Z):
    chosen = []
    for k, r in Z.items():
        if red(r, X) and red(r, Y):
            chosen.append(k)
            red(r, X, True)
            red(r, Y, True)
    return chosen


def panel_list(data):
    (a, d, *_), (b, db, *_) = data
    assert d == db
    pairs = rounds(d)
    hexagons = loops(d, 6)
    assert len(pairs) == 246 and Counter(map(len, hexagons)) == {6: 130}
    options = pairs | hexagons
    # Start with rows independent in both books. The two exchanges below
    # were found by basis exchange and are verified directly.
    chosen = set(maximize(a.copy(), b.copy(), options))
    assert len(chosen) == 97
    chosen.remove((0, 3))
    chosen.remove((1, 4))
    chosen.update(
        [
            (8, 19, 34, 57, 36, 21),
            (2, 11, 22, 39, 20, 9),
            (162, 203),
            (33, 52, 79, 108, 81, 54),
        ]
    )
    assert len(chosen) == 99
    both = {k: options[k] for k in sorted(chosen, key=lambda k: (len(k), k))}
    extra = a.copy()
    assert len(pivots(extra, both)) == 99
    extension = pivots(extra, options)
    assert len(extension) == 3
    print("Common", Counter(map(len, both)), next(iter(both)), "extra", extension)
    return both | {k: options[k] for k in extension}


def check(panel, name, menu):
    b, d, g, z = panel
    first = name == "A"
    expected = 102 if first else 99
    assert len(g) == (3616 if first else 3586)
    assert len(b) == 314 - expected
    assert len(z[2]) == (4846 if first else 4801)
    S["CLOSE"]["fit"](*z, signs=(0,))
    base = b.copy()
    assert len(pivots(base, rounds(d))) == (76 if first else 75)

    assert sum(bool(red(row, base)) for row in g.values()) == (178 if first else 147)
    target = g[233, 3, 4]
    R = S["R"]
    trips = rounds(d)
    two = add(trips[149, 186], trips[186, 233])
    assert not red(add(add(target, two), R, -8), b)
    assert not red(add(add(target, g[233, 4, 5]), R, -10), b)
    known = b.copy()
    assert red(R, known, True)
    assert red(target, known)
    candidates = trips | loops(d, 6)
    solo = []
    for k, row in candidates.items():
        tmp = known.copy()
        red(row, tmp, True)
        if not red(target, tmp):
            solo.append(k)
    assert not solo
    linked = b.copy()
    keys = list(menu)[:expected]
    assert len(pivots(linked, {k: menu[k] for k in keys})) == expected
    assert not pivots(linked, g)
    measured = b.copy()
    raw = pivots(measured, g)
    assert len(raw) == expected and len(measured) == 314

    shift = challenge(base, d, g, z)
    assert max(map(abs, shift.values())) < 10000
    assert all(not value(row, shift) for row in rounds(d).values())
    witness = (313, 3, 4) if first else (20, 27, 28)
    turn = (172, 211, 258, 313, 266, 217) if first else (9, 18, 35, 56, 37, 20)
    assert value(loops(d, 6)[turn], shift) == (1 if first else -1)
    assert value(g[witness], shift) == -1
    assert sum(g[witness].values()) == (30 if first else 8)
    print(name, len(g), len(b), len(raw), len(shift), witness)
    return raw, sorted((u, v, k) for (u, v), k in shift.items())


def predict(panel, menu, wanted):
    # Keep a formal variable for each supplied circuit and one target.
    b, _, g, _ = panel
    matrix = b.copy()
    labels = list(menu)[: 314 - len(b)]
    for k, cycle in enumerate(labels):
        assert red(add(menu[cycle], {(-1, k): 1}), matrix, True)
    r = red(add(g[wanted], {(-2, 0): 1}), matrix)
    den = r.pop((-2, 0))
    assert all(v == -1 for v, _ in r)
    answer = {labels[k]: -F(n, den) for (_, k), n in r.items()}
    # Signed relation independent of the row-reduction scaling.
    test = g[wanted]
    for key, z in answer.items():
        test = add(test, menu[key], -z)
    # Clear denominators through a common multiplier.
    scale = lcm(*(v.denominator for v in test.values()))
    assert not red({k: int(v * scale) for k, v in test.items()}, b)
    return answer


def collect():
    S["main"]()
    trials = list(S["TEST"]["R"]["H"]["panels"]())
    data = [extract(trials[i]) for i in [2, 3]]
    menu = panel_list(data)
    out = dict(circuits=list(menu))
    for i, (arm, witness) in enumerate(
        zip(("A", "B"), ((313, 3, 4), (20, 27, 28)), strict=True)
    ):
        panel = data[i]
        other = extract(trials[i + 6])
        assert panel[:3] == other[:3]
        raw, shift = check(panel, arm, menu)
        S["CLOSE"]["fit"](*other[3], {(u, v): k for u, v, k in shift})
        out[arm] = dict(local=raw, shift=shift)
        example = predict(panel, menu, witness)
        if arm == "A":
            assert example == {
                (172, 211, 258, 313, 266, 217): -1,
                (266, 313): 1,
                (217, 262): -1,
                (162, 203): 9,
                (59, 84): 9,
            }
        print("Forecast", arm, example)
        print("233", arm, predict(panel, menu, (233, 3, 4)))
    return json.dumps(out, indent=1) + "\n"


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates the table once.")
    result = collect()
    p = HERE / "panel.json"
    if sys.argv[1:]:
        with p.open("x") as f:
            f.write(result)
    assert p.read_text() == result
