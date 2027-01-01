"""Exact projection of the repeatable-delay test onto clocks at 110 and 233."""

import csv
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EDGE = run_path(str(HERE / "edge.py"))
TEST, CLOSE = EDGE["TEST"], EDGE["CLOSE"]
R, Z, S = EDGE["R"], EDGE["Z"], EDGE["S"]
add, reduce_row = EDGE["add"], EDGE["reduce_row"]
UNIT = 4


def sections(key):
    """All vertices of the subdivision in (w,t), then of each section there."""
    first = key == "A"
    limit = 3 if first else 2
    box = [(-1, 3)] if first else [(-1, 3), (-2, 1)]
    corners = {sum(p) for p in product(*box)}
    # Cut at t = l and t = l + 4 - w for every corner sum l.
    points = {(w, v + d) for w in (0, limit) for v in corners for d in (0, 4 - w)}
    for a, b in product(corners, repeat=2):
        if 0 < 4 + a - b < limit:
            points.add((4 + a - b, b))
    result = {}
    for w, t in sorted(points):
        # Intersect the box in (z[,s],h) with sum = t. Fix all but one
        # coordinate to endpoints. The last coordinate follows by subtraction.
        ranges = box + [(0, 4 - w)]
        vertices = set()
        for i, (lo, hi) in enumerate(ranges):
            for p in product(*(ranges[:i] + ranges[i + 1 :])):
                x = t - sum(p)
                if lo <= x <= hi:
                    v = p[:i] + (x,) + p[i:]
                    vertices.add((v[0], 0 if first else v[1]))
        assert vertices
        result[w, t] = vertices
    return result


def certificates():
    table = {"A": {}, "B": {}}
    with (HERE / "corners.csv").open(newline="", encoding="ascii") as source:
        reader = csv.reader(source)
        assert next(reader) == [
            "purchase",
            "w",
            "t",
            "z",
            "s",
            "sender",
            "receiver",
            "delay",
        ]
        for key, *row in reader:
            w, t, z, s, u, v, d = map(int, row)
            prices = table[key].setdefault((w, t), {}).setdefault((z, s), {})
            assert (u, v) not in prices and d >= 0 and d != UNIT
            prices[u, v] = d
    for key, groups in table.items():
        assert {p: set(g) for p, g in groups.items()} == sections(key)
    return table


def common_dates(pred, edges, cold, variants):
    """Construct weak dates. Share each new reader's entries across all vertices."""

    def node(i, e):
        return (0 if e[0] in cold else i, e)

    graph = {}
    costs = []
    contacts = {(a[0], b[0]) for a, b in edges}
    for i, prices in enumerate(variants):
        assert prices.keys() <= contacts
        for e in pred:
            graph.setdefault(node(i, e), [])
        for a, b in edges:
            x, y = node(i, a), node(i, b)
            d = prices.get((a[0], b[0]), UNIT)
            graph[x].append((y, d))
            graph[y].append((x, -d))
            costs.append((x, y, d))

    # Determine offsets inside each equality component.
    root, offset = {}, {}
    for e in graph:
        if e in root:
            continue
        root[e], offset[e] = e, 0
        todo = [e]
        for x in todo:
            for y, d in graph[x]:
                if y not in root:
                    root[y], offset[y] = e, offset[x] + d
                    todo.append(y)
                assert root[y] == e and offset[y] == offset[x] + d

    # Satisfy the remaining lower bounds on component origins.
    orders = [
        (node(i, a), node(i, b))
        for i in range(len(variants))
        for b in pred
        for a in pred[b]
    ]
    bounds = {}
    for x, y in orders:
        pair = root[x], root[y]
        d = offset[x] - offset[y]
        bounds[pair] = max(bounds.get(pair, d), d)
    origin = dict.fromkeys(root.values(), 0)
    for _ in range(len(origin)):
        changed = False
        for (a, b), d in bounds.items():
            if origin[b] < origin[a] + d:
                origin[b] = origin[a] + d
                changed = True
        if not changed:
            break
    assert not changed
    date = {x: origin[root[x]] + offset[x] for x in graph}
    assert all(date[x] <= date[y] for x, y in orders)
    assert all(date[y] - date[x] == d for x, y, d in costs)
    return [{e: date[node(i, e)] for e in pred} for i in range(len(variants))]


def replay(key, panel, groups):
    pred, succ, rc, edges, cold = EDGE["expanded"](panel)
    assert len(cold) == 79 and 233 in cold
    assert sum(e[0] in cold for e in pred) == 321
    first = key == "A"
    assert (len(pred), len(edges)) == ((9893, 4846) if first else (9801, 4801))
    assert len({(a[0], b[0]) for a, b in edges}) == 520

    basis = {}
    path, root = CLOSE["forest"](edges, basis)
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))

    def gap(u, a, b):
        x, y = rc[u, a], rc[u, b]
        assert x[1] < y[1] and root[x] == root[y]
        return add(path[y], path[x], -1)

    def zero(row):
        return not reduce_row(row, basis)

    def expect(row, n):
        assert zero(add(row, R, -n))

    EDGE["trio"](key, rc, edges, cold, gap, zero)
    expect(add(add(gap(56, 35, 36), gap(83, 21, 22)), Z), 3)
    if not first:
        expect(add(add(gap(1, 25, 26), gap(2, 32, 33)), S, -1), 2)

    w, h, total = gap(149, 9, 10), gap(190, 6, 7), gap(149, 12, 13)
    assert sum(w.values()) == sum(h.values()) == 2
    expect(add(add(w, h), total, -1), 0)
    expect(add(gap(233, 2, 3), w), 25)
    rest = gap(227, 10, 11)
    if first:
        rest = add(rest, gap(52, 65, 66))
    expect(add(w, rest), 3 if first else 2)
    back = {(149, 186): 1, (186, 149): 1}
    assert back.keys() <= {(a[0], b[0]) for a, b in edges}
    expect(add(add(total, gap(145, 13, 14)), back), 4)
    offset = 126 if first else 121
    for (width, t), variants in groups.items():
        dates = common_dates(pred, edges, cold, list(variants.values()))
        for (z, s), book in zip(variants, dates, strict=True):

            def reading(v, a, b):
                return book[rc[v, b]] - book[rc[v, a]]

            unit = 2 * UNIT
            assert reading(110, 21, 22) == unit
            assert reading(110, 28, 29) == unit * (39 if first else 36 + s)
            assert reading(110, 29, 30) == unit * (1 + z)
            assert reading(233, 2, 3) == unit * (25 - width)
            assert reading(233, 3, 5) == unit * 10
            assert reading(233, 2, 6) == unit * (offset + t)
            assert reading(190, 6, 7) == unit * (t - z - s)
            assert all(book[e] == dates[0][e] for e in pred if e[0] in cold)
    print(
        key,
        len(groups),
        "sections,",
        sum(map(len, groups.values())),
        "weak assignments. All 321 entries agree within each section.",
    )


def main():
    source = TEST["R"]["LOOPS"]
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    tables = certificates()
    panels = list(TEST["R"]["H"]["panels"]())
    assert len(panels) == 8
    for i in (2, 3, 6, 7):
        key = "B" if i % 2 else "A"
        replay(key, panels[i], tables[key])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
