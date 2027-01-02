"""Calibrate directed passage totals on matched receipts. No repair timestamps."""

from collections import Counter, defaultdict
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOW = (2034, 1941, 1942, 1937, 2032, 2039, 1939, 1580, 1583, 1576, 2045, 1948, 1641)
HIGH = (
    65180,
    65171,
    65174,
    65173,
    65178,
    65183,
    65169,
    65264,
    65271,
    65266,
    65157,
    64136,
    65277,
)


def tickets(chart, books, roster, names=HIGH):
    by_site = dict(zip(roster, names, strict=True))
    sent, heard = {}, {}
    for u, name in by_site.items():
        seen = Counter()
        i = 0
        for incoming, batch in groupby(books[u], lambda x: x % 8 >= 3):
            i += incoming
            ops = list(batch)
            assert len(set(x % 8 for x in ops)) == len(ops) <= 3
            if incoming:
                assert [x % 8 for x in ops] == sorted(x % 8 for x in ops)
            for x in ops:
                slot = x % 8 - 3 * incoming
                assert 0 <= slot < 3
                peer = chart[u][int(incoming)][slot]
                if peer not in by_site:
                    continue
                v = by_site[peer]
                seen[x % 8] += 1
                pair = (v, name) if incoming else (name, v)
                target = heard if incoming else sent
                target[*pair, seen[x % 8]] = i, x // 8
        assert i >= 80
    assert sent.keys() == heard.keys()
    result = {}
    for key, (i, b) in sent.items():
        j, c = heard[key]
        assert b == c and j > 0
        if i:
            result[key] = i, j
    return result


def equations(e, limit, alter=False):
    adj = defaultdict(list)
    labels = {}
    for (u, v, n), (i, j) in e.items():
        if max(i, j) > limit:
            continue
        x, y = (u, i), (v, j)
        k = labels.setdefault((u, v), len(labels))
        cost = 32 + int(alter and (u, v) == (65271, 65264))
        adj[x].append((y, 1 << k, cost))
        adj[y].append((x, 1 << k, -cost))
    assert len(labels) == 28 and all((v, u) in labels for (u, v) in labels)
    first = HIGH[:6] + HIGH[:1]
    second = (65174, 65169, 65264, 65271, 65266, 65173, 65174)
    links = set(pairwise(first)) | set(pairwise(second))
    links.update([(65180, 65157), (65169, 64136), (65266, 65277)])
    assert set(labels) == links | {(v, u) for u, v in links}
    # Each extra event edge closes a walk through the tree. Its integer
    # coefficients reduced modulo two are the XOR of those directed labels.
    component, depth, parity = {}, {}, {}
    rows = {}
    cid = 0
    for node in sorted(adj):
        if node in component:
            continue
        cid += 1
        component[node] = cid
        depth[node] = parity[node] = 0
        stack = [node]
        while stack:
            x = stack.pop()
            for y, bit, cost in adj[x]:
                path = parity[x] ^ bit
                if y not in depth:
                    stack.append(y)
                    depth[y] = depth[x] + cost
                    parity[y] = path
                    component[y] = cid
                    continue
                if depth[y] != depth[x] + cost:
                    return None
                row = path ^ parity[y]
                while row:
                    pivot = row.bit_length()
                    if pivot not in rows:
                        rows[pivot] = row
                        break
                    row ^= rows[pivot]
    # Enforce strictly increasing intake times at each station, including
    # space for all intervening unmatched intakes. One origin per component.
    by_site = defaultdict(list)
    for u, i in sorted(adj):
        by_site[u].append(i)
    order = []
    for u, seq in by_site.items():
        for i, j in pairwise(seq):
            x, y = (u, i), (u, j)
            order.append(
                (component[x], component[y], 32 * (j - i) + depth[x] - depth[y])
            )
    start = Counter()
    for _ in range(cid + 1):
        dirty = False
        for u, v, d in order:
            if start[v] < start[u] + d:
                start[v] = start[u] + d
                dirty = True
        if not dirty:
            break
    assert not dirty
    return len(rows), len(adj), sum(map(len, adj.values())) // 2


def read(folder):
    mod = run_path(str(folder / "midpoint.py"))
    lab = mod["LAB"]
    data = lab["load"]()
    for name in ("202/0", "202/1", "5/0"):
        level = int(name.split("/")[0])
        layouts = [lab["layout"](level, i) for i in (0, 1)]
        trials = [lab["trials"](data[f"{name}/{i}"]) for i in (0, 1)]
        for n, pair in enumerate(zip(*trials, strict=True)):
            if n not in mod["SWITCHES"]:
                continue
            values = []
            for (chart, at), books in zip(layouts, pair, strict=True):
                roster = tuple(at[u] for u in LOW)
                assert roster == (HIGH if level == 202 else LOW)
                values.append(tickets(chart, books, roster))
            assert values[0] == values[1]
            assert all(lab["reverse_intakes"](pair[0][u]) == pair[1][u] for u in roster)
            yield name, n, values[0]


def meet(e, p, q, detector):
    assert p[0] == q[0] and len(p) == len(q) and p[-1][0] != q[-1][0]
    routes = {(u, i, v): j for (u, v, _), (i, j) in e.items()}
    assert len(routes) == len(e)
    for path in (p, q):
        for (u, i), (v, j) in pairwise(path):
            assert routes[u, i, v] == j
    answer = [routes[u, i, detector] for u, i in (p[-1], q[-1])]
    assert answer[0] == answer[1]
    return answer[0]


LATER = {
    "202/0": (
        [(65171, 83), (65180, 89), (65157, 88), (65180, 90)],
        [(65171, 83), (65174, 88), (65169, 89), (65174, 89)],
        65171,
        85,
    ),
    "202/1": (
        [(65271, 81), (65266, 89), (65173, 90)],
        [(65271, 81), (65264, 89), (65169, 88)],
        65174,
        89,
    ),
    "5/0": (
        [(65174, 87), (65173, 107), (65178, 86), (65173, 108)],
        [(65174, 87), (65169, 93), (65264, 100), (65271, 88)],
        65266,
        90,
    ),
}


def check(folder=HERE.parent):
    totals = Counter()
    for name, n, e in read(folder):
        rank, _, matched = equations(e, 80)
        assert rank == 15
        totals["settings"] += 1
        totals["matched"] += matched
        # Price the mode on the same receipts, using both two-link
        # returns. The clock labels at 65180 count local intakes.
        routes = {(u, i, v): j for (u, v, _), (i, j) in e.items()}
        for i in range(1, 12):
            relay = 65171 if i % 2 else 65157
            j = routes[65180, i, relay]
            assert j <= 80 and routes[relay, j, 65180] == i + 1
        # Separate test using only source intakes later than the comparison window.
        p, q, detector, answer = LATER[name]
        assert min(i for _, i in p + q) > 80
        assert meet(e, p, q, detector) == answer
        if name == "202/0" and n == 1:
            assert equations(e, 74, True)[0] == 14
            assert equations(e, 75, True) is None
            assert equations(e, 75)[0] == 15
            p = [(65174, 73), (65169, 74), (64136, 50), (65169, 75)]
            q = [(65174, 73), (65173, 74), (65266, 74), (65271, 71)]
            assert meet(e, p, q, 65264) == 75
    assert totals == {"settings": 15, "matched": 15687}
    print(dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
