"""Price a change in the nine outward readings with one coherent opening."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
import math
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ...check_readings import check
from ..group_inertia import study as base
from ..group_inertia.paired import measure as paired
from ..stock_price.study import region

HERE = Path(__file__).parent
rnd = base.rnd
src = base.prev.src
CASES = [(list(base.START), 19), ([44, 46, 47, 40, 41, 43, 48, 51, 52], 56)]
ERR = 0.00004


def source(g, r, w):
    edges = [(r[0], r[6]), (r[3], w)]
    tips = [j for i, j in enumerate(r) if i % 3]
    assert base.check_tags(g, r, False, w) == r[::3]
    stocks = {}
    for order in permutations(edges):
        for outcomes in product(src.repair_terms(6, 0), repeat=2):
            x = [int(i in tips) for i in range(len(g))]
            x[r[0]] = x[r[3]] = 6
            for index, ((i, j), v) in enumerate(zip(order, outcomes, strict=True)):
                assert {
                    tuple(sorted((a, b))) for a, b in g.edges if {x[a], x[b]} == {0, 6}
                } == set(order[index:])
                assert abs(v.amplitude) == F(1, 2) and v.flux == 3 * (v.left == 4)
                x[i], x[j] = v.left, v.right
            tag = ("L" if x[r[0]] == 5 else "U") + ("L" if x[r[3]] == 5 else "U")
            assert stocks.setdefault(tag, x) == x
    assert len(stocks) == 4
    return stocks


def decompose(t, m, D, r):
    q = np.zeros(len(D), object)
    q[r[3]] = 1
    h = region(D, m, r, q)[0]
    graph = nx.DiGraph()
    for (i, j), f in zip(t.seams, h, strict=True):
        if f:
            a, b = (i, j) if f > 0 else (j, i)
            graph.add_edge(a, b, amount=abs(f))
    assert nx.is_directed_acyclic_graph(graph)
    paths = []
    while graph.number_of_edges():
        path = [r[3]]
        while path[-1] in r:
            path.append(min(graph.successors(path[-1])))
        edges = list(zip(path, path[1:]))
        amount = min(graph[i][j]["amount"] for i, j in edges)
        paths.append((path, amount))
        for i, j in edges:
            graph[i][j]["amount"] -= amount
            if graph[i][j]["amount"] == 0:
                graph.remove_edge(i, j)
    length = sum((len(p) - 1) * b for p, b in paths)
    assert sum(b for _, b in paths) == 1 and length == sum(abs(h))
    return h, paths, length


def transport(t, path, x):
    chain = list(zip(path, path[1:]))
    chain = chain + chain[:-1][::-1]
    y, v = base.book(t, x, chain)
    z = list(x)
    i, j = path[0], path[-1]
    z[i], z[j] = z[j], z[i]
    assert z == y
    a, b = base.book(t, y, chain)
    assert a == x and np.array_equal(b, -v)
    return v


def evaluate(t, m, D, f, r, w, h, paths, stocks, first, helper, cycle):
    n, p = [stocks[first + i] for i in "LU"]
    anchor = t.seams.index((r[3], w))
    charge = np.array([src.Q[i] for i in n], object)
    other = charge.copy()
    other[r[3]] = 0
    other[w] = -3
    assert np.array_equal(other, [src.Q[i] for i in p])
    N = region(D, m, r, charge)[1]
    P = region(D, m, r, other)[1]
    q = charge.copy()
    q[r[0]], q[r[6]] = -3, 0
    e = D.T @ (m.exact @ q)
    if first == "U":
        e[t.seams.index((r[0], r[6]))] += 3 * m.den
    e += m.den * cycle.astype(object)
    assert list(D @ e) == list(m.den * charge)
    c = f.write @ np.asarray(e / m.den, float)
    b = 3 * D[:, anchor].astype(object)
    offset = [np.zeros(len(t.seams), int) for _ in range(2)]
    target = w
    if helper:
        target = helper[-1]
        base.check_tags(m.graph, r, False, target)
        for i, x in enumerate([n, p]):
            offset[i] = transport(t, helper, x)
            x[w], x[target] = x[target], x[w]
        assert not any(offset[0])

    def listen(vs):
        a = [f.write @ v + i * 3 * f.write[:, anchor] for i, v in enumerate(vs)]
        W = [base.cost(m, charge + i * b + D @ v) for i, v in enumerate(vs)]
        return paired.overlap(f, 1, c, a, W)

    idle = listen(offset)
    total = 0
    decoded = 0
    eps = 0
    data = []
    for path, weight in paths:
        j, k = [transport(t, path, x) for x in (n, p)]
        filled = path[-1] == target
        assert np.array_equal(k, -j if filled else j * 0)
        driven = listen([offset[0] + j, offset[1] + k])
        entries = []
        for i, v in enumerate([j, k]):
            incoming = e + m.den * (
                offset[i] + i * 3 * (np.arange(len(e)) == anchor)
            ).astype(object)
            entries.append(
                F(int(v @ (2 * incoming + m.den * v.astype(object))), 18 * m.den)
            )
        delta = entries[0] - entries[1]
        phase = 6 * np.angle(driven * idle.conjugate())
        assert abs(phase - float(delta)) < 1e-9, (w, path, helper, phase, float(delta))
        # Isolate the term linear in the incoming field.
        slope = F(1, 2) if filled else 1
        subtract = F(int(j[anchor]), 6) if filled else F(int(j @ j), 18)
        value = slope * delta - subtract
        assert value == F(int(e @ j), 9 * m.den)
        total += weight * value
        decoded += float(weight) * (float(slope) * phase - float(subtract))
        eps += (
            float(weight * slope)
            * 6
            * (math.asin(ERR / abs(idle)) + math.asin(ERR / abs(driven)))
        )
        data.append(paired.blank(driven))
    assert (
        -total - h @ h / 2 == N - P
        and abs(-decoded - float(h @ h) / 2 - float(N - P)) < 1e-9
    )
    return dict(
        idle=paired.blank(idle),
        driven=data,
        error=rnd(eps),
        gap=rnd(-decoded - float(h @ h) / 2),
    )


def layout(t, m, D, f, r, w):
    stocks = source(m.graph, r, w)
    # Identification control with one extra neutral upper at holder 0.
    assert 0 not in r and w != 0
    assert not set(m.graph[0]) & set(r + [w])
    for x in stocks.values():
        y = x.copy()
        y[0] = 4
        assert [src.Q[a] for a in y] == [src.Q[a] for a in x]
        assert x.count(4) == x.count(5) == 2
        assert y.count(4) - y.count(5) == 1
    h, paths, length = decompose(t, m, D, r)
    assert not (f.c.T @ np.asarray(h, float)).round(10).any()
    anchor = t.seams.index((r[3], w))
    assert h @ h == h[anchor]
    helper = min(nx.all_shortest_paths(m.graph, w, 10))
    assert 10 not in [path[-1] for path, _ in paths]
    k = t.seams.index((14, 17) if w == 19 else (40, 43))
    a = int(np.flatnonzero(f.c[k])[0])
    pulse = (f.c[:, a] * f.c[k, a]).astype(int)
    assert not (D @ pulse).any()
    reports = []
    for first in "LU":
        q = np.array([src.Q[i] for i in stocks[first + "L"]], object)
        u = q.copy()
        u[r[3]] = 0
        n, p = [region(D, m, r, x)[1] for x in (q, u)]
        out = [
            evaluate(
                t,
                m,
                D,
                f,
                r,
                w,
                h,
                paths,
                {k: v.copy() for k, v in stocks.items()},
                first,
                site,
                c,
            )
            for site, c in (([], pulse * 0), ([], pulse), (helper, pulse * 0))
        ]
        reports.append(
            dict(
                first=first,
                neutral=str(n),
                positive=str(p),
                gap=str(n - p),
                margin=rnd(n - p - F(1, 6)),
                banks=out,
            )
        )
    avg = sum(F(x["gap"]) for x in reports) / 2
    minimum = min(F(x["gap"]) for x in reports)
    # Two upper labels at full release, zero price for both lowers.
    assert all(x["margin"] < 0.15 for x in reports)
    assert all(F(x["gap"]) < F(1, 3) for x in reports)
    return dict(
        critical=rnd(2 * minimum),
        extra_upper=dict(
            site=0,
            field=0,
            signed="1/6",
            threshold=rnd(minimum - F(1, 6)),
            after_error=rnd(minimum - F(1, 6) - F(616, 1000000)),
        ),
        two_upper=rnd(avg - F(1, 3)),
        holders=r,
        station=w,
        helper=helper,
        face=a,
        paths=[dict(path=p, weight=str(b)) for p, b in paths],
        length=str(length),
        resistance=str(h @ h),
        records=reports,
        mean=rnd(avg),
        margin=rnd(avg - F(1, 6)),
    )


def run(mounted=False):
    raw = (base.HERE / "result.json").read_bytes()
    head = json.loads(raw)
    t, m, D, f, d = base.chart(mounted)
    assert (
        d == head["archive_sha256"]
        and head["manifest_sha256"] == base.prev.old.source.PINS[0]
    )
    assert max(x for _, x in m.graph.degree) == 3
    assert all(m.graph.degree[i] == 3 for i in [17, 32, 33, 40, 44, 46])
    data = [layout(t, m, D, f, r, w) for r, w in CASES]
    return dict(
        **{
            k: head[k] for k in ("release", "manifest_sha256", "archive_sha256", "seed")
        },
        prior_sha256=sha256(raw).hexdigest(),
        paired_sha256=sha256((paired.HERE / "result.json").read_bytes()).hexdigest(),
        precision=ERR,
        layouts=data,
    )


if __name__ == "__main__":
    result = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(path.read_bytes()), {}, floats=1e-8)
    for x in result["layouts"]:
        print(
            x["paths"], x["resistance"], x["length"], x["face"], x["mean"], x["margin"]
        )
        print(
            [
                (r["gap"], r["margin"], [k["error"] for k in r["banks"]])
                for r in x["records"]
            ]
        )
