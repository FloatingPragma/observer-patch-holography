"""A cut carrying an entire signed constituent and the cost of detaching it."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
import json
import sys

import networkx as nx
import numpy as np

from ..relocation_work import measure as prev

m = prev.m
source = m.src.prior.loc.src
HERE = Path(__file__).parent
FORK = {"A": (46, 47, 44, 64), "B": (33, 35, 34, 13), "C": (77, 57, 59, 38)}
SCALE = 10**10


def response(C, areas):
    # 2 E - h C A^-1 Phi after a single fresh electric write.
    corners = np.rint(6 * areas).astype(int)
    assert np.allclose(corners / 6, areas, atol=1e-14, rtol=0)
    n = lcm(*(3 * int(k) for k in corners))
    identity = np.eye(len(C), dtype=int)
    one = 2 * n * identity - (C * (2 * n // (3 * corners))) @ C.T
    H = [2 * identity.astype(object), one.astype(object)]
    for _ in range(5):
        H.append(H[1] @ H[-1] - n**2 * H[-2])
    return [v * n ** (6 - i) for i, v in enumerate(H)], n**6


def choices(g, triple, fixed):
    # Ignore vacancy pairs and exchanges of the two equal-charge colours.
    _, a, b = triple
    for q in product(*[[i, *sorted(set(g[i]) - fixed)] for i in triple]):
        if len(set(q)) != 3 or q[1:] == (b, a):
            continue
        edges = tuple(
            sorted({tuple(sorted((i, j))) for i, j in zip(triple, q) if i != j})
        )
        if len(set(sum(edges, ()))) == 2 * len(edges):
            yield (q[0], *sorted(q[1:])), edges


def routes(g, layout):
    (w, b, x, y), pairs = layout
    start = (w, *pairs[0])
    rest = {b, x, *sum(pairs[1:], ())}
    fixed = rest | {y}
    assert len({i for i in start if set(g[i]) - set(start) - fixed}) == 1
    history = [{start: []}]
    for _ in range(5):
        layer = defaultdict(list)
        for tri in history[-1]:
            for dest, edges in choices(g, tri, fixed):
                layer[dest].append((tri, edges))
        history.append(layer)
        if len(history) < 6:
            assert not any(set(start).isdisjoint(q) for q in layer)

    def trace(q, k):
        if not k:
            yield []
        else:
            for p, edges in history[k][q]:
                for path in trace(p, k - 1):
                    yield path + [edges]

    for q in sorted(history[-1]):
        if (
            set(start).isdisjoint(q)
            and q[1] in g[q[2]]
            and set(g[q[0]]).intersection(q[1:])
        ):
            split = int(not nx.is_connected(g.subgraph(set(q) | rest)))
            for path in trace(q, 5):
                yield split, path


def paired(layout, name, split, extra):
    (w, _, _, _), pairs = layout
    a, b = pairs[0][::-1] if name == "C" else pairs[0]
    u, v, z, branch = FORK[name]
    first, second = (branch, v) if split else (v, branch)
    moves = [
        [(w, b), (a, u)],
        [(b, a), (u, v)],
        [(a, u), (v, z), (w, b)],
        [(b, a), (u, first)],
    ]
    if extra:
        moves.append([(u, second)])
    return moves + [[(a, u), (z, v)]]


def ledger(t, g, meter, layout, kernel):
    (a, b, x, y), pairs = layout
    H, n = kernel
    P = meter.exact
    U = 18 * meter.den * n
    tips = sum(pairs, ())
    V = sum((P[:, i] for i in tips)) - 3 * (P[:, a] + P[:, b])
    E = [(V[i] - V[j]) * n for i, j in t.seams]
    ids = {v: k for k, v in enumerate(t.seams)}
    Q = m.src.prior.Q

    def shot(i, j, f):
        return (ids[i, j], f) if i < j else (ids[j, i], -f)

    def run(path, first, side, detail=False):
        # Lists of signed writes ordered by matched continuing count.
        writes = [[shot(a, x, 3 * first), shot(b, y, 3 * side)]]
        s = [0] * 80
        for i in tips:
            s[i] = 1
        s[a], s[x] = (4, 5) if first else (5, 4)
        s[b], s[y] = (4, 5) if side else (5, 4)
        pos = [a, *pairs[0]]
        trail = []
        costs = []
        value = 0
        for k, row in enumerate(path, 1):
            assert len({v for e in row for v in e}) == len(row) * 2
            move = {}
            impulses = []
            for i, j in row:
                term = prev.swap(s[i], s[j])
                assert term.flux == Q[s[j]] - Q[s[i]] and term.amplitude == 1
                s[i], s[j] = term.left, term.right
                move[i], move[j] = j, i
                if term.flux:
                    impulses.append(shot(i, j, int(term.flux)))
            for i, f in impulses:
                field = sum(
                    H[k - d][i, j] * h for d, old in enumerate(writes) for j, h in old
                )
                value += f * (f * U // 18 + 2 * E[i] + meter.den * field)
            costs.append(F(value, U))
            writes.append(sorted(impulses))
            pos = [move.get(i, i) for i in pos]
            trail.append(pos)
        if not detail:
            return max([F(0), *costs])
        final_pairs = (tuple(pos[1:]), *pairs[1:])
        weak = {i for i in g if s[i] in (4, 5)}
        low = {i for i in g if s[i] == 5}
        tagged, parts = m.statuses(g, final_pairs, weak, low, side)
        assert tagged == [[pos[0], b, x]] and len(parts) == 1
        assert len(set(pos) & {a, *pairs[0]}) == 0
        assert [s[i] for i in pos] == [4 if first else 5, 1, 1]
        start = meter.work((tips, ((a, x)[first], (b, y)[side])))
        after = meter.work((sum(final_pairs, ()), tuple(low)))
        return dict(
            path=trail,
            parts=parts[0],
            costs=costs,
            stationary=after - start,
            writes=writes[1:],
        )

    return run


def ticks(x):
    return round(x * SCALE)


def summarize(g, name, run):
    layout = m.LAYOUTS[name]
    paths = list(routes(g, layout))
    counts = [sum(j == i for j, path in paths) for i in (0, 1)]
    regular = [paired(layout, name, i, False) for i in (0, 1)]
    for i, p in enumerate(regular):
        normal = [tuple(sorted(tuple(sorted(e)) for e in row)) for row in p]
        assert (i, normal) in paths
    witness = [paired(layout, name, i, True) for i in (0, 1)]
    assert sorted(sum(witness[0], [])) == sorted(sum(witness[1], []))
    opt = [[], []]
    samples = []
    for first, side in product(range(2), repeat=2):
        floor = []
        for i in (0, 1):
            peaks = [run(path, first, side) for j, path in paths if j == i]
            floor.append(ticks(min(peaks)))
            opt[i].append(peaks)
        baseline = [ticks(run(p, first, side)) for p in regular]
        left, right = [run(p, first, side, True) for p in witness]
        assert (left["parts"], right["parts"]) == (1, 2)
        same = left["writes"] == right["writes"]
        assert same == bool(first)
        assert (left["costs"] == right["costs"]) == same
        if first:
            assert left["stationary"] == right["stationary"]
        samples.append(
            dict(
                word=m.src.KEYS[2 * first + side],
                floor=floor,
                five=baseline,
                bills=[[ticks(v) for v in p["costs"]] for p in (left, right)],
                same_writes=same,
            )
        )

    def save(path):
        return [[list(e) for e in row] for row in path]

    # Require no positive change at any wait on either first-upper word.
    splits = [p for j, p in paths if j]
    price, quiet = min(
        (max(x), p)
        for x, p in zip(zip(*opt[1], strict=True), splits, strict=True)
        if not any(x[2:])
    )
    pay = []
    for side in (0, 1):
        out = run(quiet, 1, side, True)
        assert out["parts"] == 2 and max(out["costs"]) < 0
        pay.append([ticks(z) for z in out["costs"]])
    return dict(
        layout=name,
        counts=counts,
        drain=save(quiet),
        drain_costs=pay,
        moves=list(map(save, witness)),
        locations=[p["path"] for p in (left, right)],
        common=[ticks(min(map(max, zip(*v, strict=True)))) for v in opt],
        samples=samples,
    )


MATCHED = {"A": (34, 73, 75), "B": (57, 38, 77), "C": (59, 57, 77)}


def limit(g, name, meter):
    layout = m.LAYOUTS[name]
    (a, b, x, y), pairs = layout
    rest = {b, x, *sum(pairs[1:], ())}
    free = set(g) - rest - {y}
    worlds = []
    for i in sorted(free):
        for j, k in combinations(sorted(free.intersection(g[i])), 2):
            sites = {i, j, k}
            assert not g.has_edge(j, k)
            if nx.is_connected(g.subgraph(rest | sites)):
                continue
            for w in sorted(sites):
                worlds.append((w, *sorted(sites - {w})))
    rows = []
    for j, (tips, low) in enumerate(m.src.charges(layout)):
        before = meter.work((tips, low))

        def gap(triple, check=None):
            w, i, k = triple
            newlow = tuple(w if v == a else v for v in low)
            newpairs = ((i, k), *pairs[1:])
            if check:
                assert set(triple).isdisjoint({a, *pairs[0]})
                assert m.statuses(g, newpairs, {w, b, x, y}, set(newlow), j % 2) == (
                    [[w, b, x]],
                    [check],
                )
            return meter.work((sum(newpairs, ()), newlow)) - before

        target = MATCHED[name]
        shift = gap(target, 1)
        prices = [(gap(p), p) for p in worlds]
        diff, close = min(prices, key=lambda p: abs(p[0]))
        lowbound = min(v for v, _ in prices)
        assert max(abs(v) for v, _ in prices) < 1
        if name == "A":
            assert (abs(diff) > abs(shift)) == (j >= 2)
        alt = [] if name == "A" else [39 if name == "B" else 38, *target[1:]]
        if alt:
            assert (gap(alt, 2) == shift) == (j >= 2)
        rows.append(
            dict(
                matched=str(shift),
                closest=list(close),
                gap=str(diff),
                lowest=str(lowbound),
            )
        )
    return dict(connected=list(target), detached=alt, count=len(worlds), costs=rows)


def run(mounted=False):
    t, C, area, _, _, sha = source.chart(1, mounted)
    g = nx.Graph(t.seams)
    prev_file = prev.HERE / "result.json"
    prior = json.loads(prev_file.read_bytes())
    assert prior["manifest_sha256"] == source.PINS[0] and prior["archive_sha256"] == sha
    assert [r["layout"] for r in prior["records"][::2]] == list(FORK)
    meter = m.src.prior.Meter(g)
    H = response(C.toarray().astype(int), area)
    rows = [
        summarize(g, name, ledger(t, g, meter, layout, H))
        for name, layout in m.LAYOUTS.items()
    ]
    for row in rows:
        row["reference"] = limit(g, row["layout"], meter)
    return dict(
        release=prior["release"],
        seed=2026120113,
        manifest_sha256=source.PINS[0],
        archive_sha256=sha,
        prior_sha256=source.digest(prev_file),
        unit=SCALE,
        layouts=rows,
    )


if __name__ == "__main__":
    ans = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(ans, indent=2) + "\n")
    assert json.loads(path.read_bytes()) == ans
    for r in ans["layouts"]:
        print(r["layout"], r["counts"], r["common"])
        print(r["drain_costs"], r["reference"]["count"])
