"""Can longer bursts have different handling times? Work on each release separately."""

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
LOW = R["LOW"] + (1616, 1993)
HIGH = R["HIGH"] + (65252, 65163)


def sizes(books, roster):
    counts = {}
    for u, w in zip(HIGH, roster, strict=True):
        i = 0
        intake = 0
        for incoming, batch in groupby(books[w], lambda x: x % 8 >= 3):
            k = len(list(batch))
            if incoming:
                intake = k
                i += 1
            elif i and i <= 80:
                assert 1 <= k <= 3 and intake == k
                counts[u, i] = k
    return counts


def two_bearings(edges):
    """Compare bearings in a pair of spatial fits. Coords are (x, y sqrt(3), z)/2."""
    grid = (
        (2, 0),
        (1, 1),
        (-1, 1),
        (-2, 0),
        (-1, -1),
        (1, -1),
        (-2, 2),
        (-4, 2),
        (-5, 1),
        (-4, 0),
        (4, 0),
        (-1, 3),
        (-5, -1),
        (-4, -2),
        (-2, -2),
    )
    points = {u: (x, y, 0) for u, (x, y) in zip(HIGH, grid, strict=True)}

    def distance(i, j):
        x, y, z = (a - b for a, b in zip(points[i], points[j], strict=True))
        return x * x + 3 * y * y + z * z

    for leaf, opposite in (((4, 0, 0), 12), ((2, 0, 2), 8)):
        points[65157] = leaf
        assert len(set(points.values())) == len(HIGH)
        assert all(distance(u, v) == 4 for u, v in edges)
        assert distance(65157, 65171) == opposite


def rank(e, counts, alter=None):
    adj = defaultdict(list)
    edges = {}
    waits = {}
    for (u, v, _), (i, j) in e.items():
        if max(i, j) > 80:
            continue
        x, y = (u, i), (v, j)
        delay = u, counts[x]
        link = edges.setdefault((u, v), len(edges))
        h = waits.setdefault(delay, len(waits))
        mask = (1 << link) | (1 << (34 + h))
        d = 32 + int(delay == alter)
        adj[x].append((y, mask, d))
        adj[y].append((x, mask, -d))
    assert len(edges) == 34 and all((v, u) in edges for u, v in edges)
    two_bearings(edges)
    seen = {65180}
    for _ in HIGH:
        seen |= {v for u, v in edges if u in seen}
    assert seen == set(HIGH)
    if alter:
        assert alter in waits and any(
            u == alter[0] and (u, k) != alter for u, k in waits
        )
    basis = {}
    depth = {}
    parity = {}
    component = {}
    nc = 0
    for root in sorted(adj):
        if root in depth:
            continue
        nc += 1
        depth[root] = parity[root] = 0
        component[root] = nc
        stack = [root]
        while stack:
            x = stack.pop()
            for y, mask, d in adj[x]:
                path = parity[x] ^ mask
                if y not in depth:
                    depth[y] = depth[x] + d
                    parity[y] = path
                    component[y] = nc
                    stack.append(y)
                    continue
                if depth[x] + d != depth[y]:
                    return None
                row = path ^ parity[y]
                while row:
                    pivot = row.bit_length()
                    if pivot not in basis:
                        basis[pivot] = row
                        break
                    row ^= basis[pivot]
    # Confirm an increasing assignment along each observer's book.
    constraints = []
    for u in HIGH:
        previous = None
        for j in range(1, 81):
            x = u, j
            if x not in depth:
                continue
            if previous is not None:
                constraints.append(
                    (
                        component[previous],
                        component[x],
                        depth[previous] + 32 * (j - previous[1]) - depth[x],
                    )
                )
            previous = x
    start = Counter()
    for _ in range(nc + 1):
        dirty = False
        for u, v, d in constraints:
            if start[u] + d > start[v]:
                start[v] = start[u] + d
                dirty = True
        if not dirty:
            break
    if dirty:
        return None
    return len(waits), len(basis), sum(map(len, adj.values())) // 2


def check(folder=HERE.parent):
    mod = run_path(str(folder / "midpoint.py"))
    lab = mod["LAB"]
    data = lab["load"]()
    totals = Counter()
    for name in ("202/0", "202/1", "5/0"):
        level = int(name.split("/")[0])
        layouts = [lab["layout"](level, flip) for flip in (0, 1)]
        runs = [lab["trials"](data[f"{name}/{flip}"]) for flip in (0, 1)]
        for i, pair in enumerate(zip(*runs, strict=True)):
            if i not in mod["SWITCHES"]:
                continue
            values = []
            for (chart, at), books in zip(layouts, pair, strict=True):
                roster = tuple(at[u] for u in LOW)
                assert roster == (LOW if level == 5 else HIGH)
                e = R["tickets"](chart, books, roster, HIGH)
                values.append((e, sizes(books, roster)))
            assert all(lab["reverse_intakes"](pair[0][u]) == pair[1][u] for u in roster)
            assert values[0] == values[1]
            e, n = values[0]
            result = rank(e, n)
            routes = {(u, a, v): b for (u, v, _), (a, b) in e.items()}
            seq = [
                n[65157, routes[65180, t, 65157]]
                for t in (2, 4, 6, 8, 10, 12, 14, 16, 18, 20)
            ]
            assert seq == [2] * 10
            waits, order, _ = result
            assert (waits, order) == ((35, 39) if level == 202 else (37, 39))
            assert rank(e, n, (65180, 1)) is None
            if level == 5:
                for u in (65157, 64136):
                    assert rank(e, n, (u, 1)) == result
            else:
                assert rank(e, n, (65157, 1)) is None

            totals[level] += result[-1]
    assert totals == {202: 13219, 5: 5899}
    print(dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
