"""Three launch ports, matched returns and a stationary work test on the same owners."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json
import gzip

import networkx as nx

from ..layers import read as layers
from ....light_area.collective import pilot

HERE = Path(__file__).resolve().parent
HOME = pilot.HOME
WINDOW = 6


def contacts(g, src, reply):
    """Prepare a unit write on each of two distinct ports in succession."""
    a, b = src
    i, j = reply
    assert set(src).isdisjoint(reply) and g.has_edge(i, j)
    # After the first positive shift, a holds the colour and b the neutral label.
    after = {a: 1, b: 4}
    if j in after:
        after[i] = 5 - after[j]
    else:
        after.setdefault(i, 4)
        after[j] = 5 - after[i]
    labels = {**after, a: 4, b: 1}
    k = sum(x == 1 for x in labels.values())
    spare = sorted(set(g) - set(labels))
    labels.update(zip(spare[: 4 - k], [5] + [2] * (3 - k), strict=True))
    assert sum(layers.CHARGE[u] for u in labels.values()) == 0

    def move(e):
        x, y = e
        op = layers.swap_term(labels[x], labels[y])
        assert op.amplitude == 1 and op.collar is None
        labels[x], labels[y] = op.left, op.right
        return op.flux

    assert move(src) == 1 and all(labels[v] == t for v, t in after.items())
    sign = move(reply)
    assert abs(sign) == 1
    return sign


def arrivals(data, src):
    _, cols, n, depth, _, _, g, _, _ = data
    sides = pilot.signs(cols)
    assert len(sides[src]) == 2
    support = {src}
    seen = {u: (0, src, F(1)) for u in src}
    for t, row in enumerate(pilot.direct(cols, n, {src: 1}, WINDOW), 1):
        assert all(len(sides[e]) == 2 for e in support)
        used = {i for e in support for i in sides[e]}
        assert max(depth[i] for i in used) <= t + 1
        support.update(e for i in used for e in cols[i])
        assert row.keys() <= support
        for e, x in sorted(
            row.items(),
            key=lambda item: (-abs(item[1]), len(set(item[0]) & set(src)), item[0]),
        ):
            for u in e:
                seen.setdefault(u, (t, e, x))
    # Independent return polynomial. The first nonzero response at t
    # is the corresponding entry of (-C diag(2/(3n)) C^T)^t.
    p = {src: F(1)}
    by_time = defaultdict(list)
    for u, (t, e, x) in seen.items():
        if t:
            by_time[t].append((u, e, x))
    stamp = []
    pending = {e for t, e, x in seen.values() if t}
    for t in range(1, WINDOW + 1):
        out = defaultdict(F)
        for i in sorted({i for e in p for i in sides[e]}):
            w = -F(2, 3 * n[i]) * sum(c * p.get(e, 0) for e, c in cols[i].items())
            if w:
                for e, c in cols[i].items():
                    out[e] += w * c
        p = {e: x for e, x in out.items() if x}
        now = {e for u, e, x in by_time[t]}
        assert (pending & p.keys()) == now
        pending -= now
        for u, e, x in sorted(by_time[t]):
            sign = contacts(g, src, e)
            assert p[e] == x
            local = x * (1 if u == e[0] else -1)
            returned = sign * x * (1 if HOME == src[0] else -1)
            stamp.append([u, t, *e, str(local), str(returned), 2 * t, 2 * t + 1])
    assert not pending
    return {u: z[0] for u, z in seen.items()}, stamp


def hull(d, g, rows, i):
    active = {u for u, t in d.items() if t <= i}
    filled = set()
    for cc in nx.connected_components(g.subgraph(g.nodes - active)):
        if not (
            cc & d.keys()
            or any(v not in rows and k != 3 for u in cc for v, _, k in rows[u])
        ):
            filled.update(cc)
    inside = active | filled
    assert all(v in rows or s == 3 for u in inside for v, _, s in rows[u])
    boundary = sorted(nx.edge_boundary(g, inside))
    errors = [
        (u, v, d.get(u), d.get(v))
        for u, v in boundary
        if d.get(u) != i or d.get(v) != i + 1
    ]
    return inside, boundary, errors


def work(edges, tree):
    launches = layers.separate(edges)
    cost = 0
    for group in launches:
        changes, price = layers.launch(group, tree)
        assert {layers.orient(a, b) for a, b in group} == set(changes.items())
        cost += price
    assert cost == len(edges)
    return dict(
        conductance=cost,
        groups=list(map(len, launches)),
        work_per_squared_charge=str(F(1, 36 * cost)),
        sha256=layers.digest(launches),
    )


def trial(g, d, hulls):
    inside = hulls[4][0]
    floaters = hulls[5][0] - inside
    outer = set(g) - inside - floaters
    assert all(d.get(u) == 4 and d.get(v) in (5, 6) for u, v in hulls[4][1])
    assert all(d.get(v) == 6 and d.get(u) in (4, 5) for u, v in hulls[5][1])
    assert all(len(g[v]) <= 3 for v in floaters)
    # Integer units of 1/18. Two averaging rounds. Missing ports keep the old value.
    voltage = {v: 9 if v in floaters else 18 * int(v in inside) for v in g}
    energy = []
    for k in range(3):
        assert all(voltage[v] == 18 for v in inside) and all(
            not voltage[v] for v in outer
        )
        energy.append(
            str(F(sum((voltage[u] - voltage[v]) ** 2 for u, v in g.edges), 18**2))
        )
        if k < 2:
            future = voltage.copy()
            for v in floaters:
                value = sum(voltage[a] for a in g[v]) + (3 - len(g[v])) * voltage[v]
                assert value % 3 == 0
                future[v] = value // 3
            voltage = future
    # Calibrate every nonzero term of the final inequality with disjoint
    # unit moves on matched arms, keeping the measured increments separate.
    batches = []
    busy = []
    for a, b in sorted(
        tuple(sorted(e)) for e in g.edges if voltage[e[0]] != voltage[e[1]]
    ):
        j = next(
            (k for k, u in enumerate(busy) if a not in u and b not in u), len(busy)
        )
        if j == len(busy):
            batches.append([])
            busy.append(set())
        batches[j].append((a, b))
        busy[j].update([a, b])
    tree = nx.bfs_tree(g, HOME, sort_neighbors=sorted)
    measured = 0
    for group in batches:
        moves, price = layers.launch(group, tree)
        assert price == sum(x * x for x in moves.values())
        measured += sum(
            ((voltage[a] - voltage[b]) * x) ** 2 for (a, b), x in moves.items()
        )
    assert F(measured, 18**2) == F(energy[-1]) < 15
    return dict(
        floating=len(floaters),
        work_groups=list(map(len, batches)),
        trial_edges_sha256=layers.digest(batches),
        upper=energy,
        voltage_hash=layers.digest(sorted((v, voltage[v]) for v in floaters)),
    )


def one(data, src, marks):
    _, _, _, _, _, rows, g, _, _ = data
    d, stamp = arrivals(data, src)
    marks.append(stamp)
    hulls = {i: hull(d, g, rows, i) for i in range(1, 6)}
    tree = nx.bfs_tree(g, HOME, sort_neighbors=sorted)
    base = dict(
        port=list(src),
        responders=len(stamp),
        smallest=str(min(abs(F(t[4])) for t in stamp)),
        counts=[sum(t[1] == i for t in stamp) for i in range(1, 7)],
        echoes_hash=layers.digest(stamp),
        examples=[next(t for t in stamp if t[1] == i) for i in range(1, 7)],
        bypass=[
            list(e) for e in sorted(set(e for i in range(1, 6) for e in hulls[i][2]))
        ],
    )
    if any(hulls[i][2] for i in (1, 2, 3)):
        return base
    prices = [work(hulls[i][1], tree) for i in (1, 2, 3)]
    m = [x["conductance"] for x in prices]
    z, _ = layers.classify(m)
    m4 = layers.prediction(z, *m[1:])
    m5 = layers.prediction(z, m[2], m4)
    return dict(
        **base,
        work=prices,
        reference=str(z),
        fourth=str(m4 * m5 / (m4 + m5)),
        bound=trial(g, d, hulls),
    )


def read(root=None, marks=None):
    if marks is None:
        marks = []
    data = pilot.geometry(root)
    src = data[0]
    rows = [
        one(data, e, marks)
        for e in sorted(tuple(sorted((HOME, v))) for v in data[6][HOME])
    ]
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports=src["ports_sha256"],
        observer=HOME,
        launches=rows,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", type=Path)
    parser.add_argument(
        "--marks", type=Path, help="Also save all arrival and reply comparisons"
    )
    if not __debug__:
        raise RuntimeError("Run with checks enabled.")
    args = parser.parse_args()
    visits = []
    result = read(args.mounted, visits)
    if args.marks:
        args.marks.write_bytes(
            gzip.compress(json.dumps(visits, separators=(",", ":")).encode(), mtime=0)
        )
    print(json.dumps(result, indent=2))
