"""Test door-dependent waiting against matched payments on fifteen stations."""

from collections import Counter, defaultdict
from itertools import groupby, pairwise
from pathlib import Path
from runpy import run_path
from fractions import Fraction
from math import gcd, lcm

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "flight/jobs.py"))
M = run_path(str(HERE / "midpoint.py"))
LOW, HIGH = J["LOW"], J["HIGH"]


def paying(chart, books, roster):
    paid = {}
    for name, u in zip(HIGH, roster, strict=True):
        i = 0
        for inc, batch in groupby(books[u], lambda q: q % 8 >= 3):
            if inc:
                i += 1
                if i > 80:
                    break
                pay = tuple(chart[u][1][q % 8 - 3] for q in batch)
            elif i:
                assert len(list(batch)) == len(pay)
                paid[name, i] = pay
    return paid


def records():
    lab = M["LAB"]
    data = lab["load"]()
    for name in ("202/0", "202/1", "5/0"):
        level = int(name.split("/")[0])
        layouts = [lab["layout"](level, flip) for flip in (0, 1)]
        runs = [lab["trials"](data[f"{name}/{flip}"]) for flip in (0, 1)]
        for i, pair in enumerate(zip(*runs, strict=True)):
            if i not in M["SWITCHES"]:
                continue
            rows = []
            for (chart, at), books in zip(layouts, pair, strict=True):
                roster = tuple(at[u] for u in LOW)
                assert roster == (LOW if level == 5 else HIGH)
                rows.append(
                    (
                        J["R"]["tickets"](chart, books, roster, HIGH),
                        paying(chart, books, roster),
                    )
                )
            e, n = rows[0]
            assert all(lab["reverse_intakes"](pair[0][u]) == pair[1][u] for u in roster)
            assert rows[1] == (e, {x: h[::-1] for x, h in n.items()})
            yield name, i, e, n


def reduce(row, piv):
    """Eliminate a signed sum using exact integer row operations."""
    while row:
        k = max(row)
        if k not in piv:
            break
        a, b = piv[k][k], row[k]
        row = {
            q: r
            for q in row.keys() | piv[k].keys()
            if (r := a * row.get(q, 0) - b * piv[k].get(q, 0))
        }
        if row:
            g = gcd(*row.values())
            if g > 1:
                row = {q: v // g for q, v in row.items()}
    return row


def system(e, n):
    adj = defaultdict(list)
    labels = {}
    for (u, v, _), (i, j) in e.items():
        if max(i, j) > 80:
            continue
        c = labels.setdefault(("f", u, v), len(labels))
        h = labels.setdefault(("h", u, n[u, i]), len(labels))
        x, y = (u, i), (v, j)
        adj[x].append((y, c, h, 1))
        adj[y].append((x, c, h, -1))
    # Build a path to each matched intake. Any other path must agree.
    piv = {}
    date = {}
    for x in sorted(adj):
        if x in date:
            continue
        date[x] = {}
        loop = [x]
        for t in loop:
            for y, c, h, s in adj[t]:
                eq = date[t].copy()
                eq[c] = eq.get(c, 0) + s
                eq[h] = eq.get(h, 0) + s
                if y not in date:
                    date[y] = eq
                    loop.append(y)
                    continue
                row = {
                    q: r
                    for q in eq.keys() | date[y].keys()
                    if (r := eq.get(q, 0) - date[y].get(q, 0))
                }
                row = reduce(row, piv)
                if row:
                    piv[max(row)] = row
    return labels, piv, adj


def circuits(labels, piv):
    links = {u: set() for u in HIGH}
    for s, u, t in labels:
        if s == "f":
            links[u].add(t)
    cycles = []
    for u in HIGH:
        stack = [[u]]
        for path in stack:
            for v in links[path[-1]]:
                if v == u and len(path) == 6 and path[1] < path[-1]:
                    cycles.append(path + [v])
                if v > u and v not in path and len(path) < 6:
                    stack.append(path + [v])
    assert [c[0] for c in sorted(cycles)] == [65163, 65169, 65171]
    for loop in sorted(cycles):
        row = {}
        for u, v in pairwise(loop):
            row[labels["f", u, v]] = 1
            row[labels["f", v, u]] = -1
        yield loop, reduce(row, piv)


def vectors(labels, piv):
    """One integer solution per free column for constructing timing controls."""
    for free in range(len(labels)):
        if free in piv:
            continue
        v = {free: 1}
        for col in sorted(piv):
            row = piv[col]
            dot = sum(a * v.get(q, 0) for q, a in row.items())
            if dot:
                v[col] = -Fraction(dot, row[col])
        d = lcm(*(x.denominator for x in v.values()))
        yield {k: int(v[i] * d) for k, i in labels.items() if i in v}


def loopdiff(c, v):
    return sum(v.get(("f", u, w), 0) - v.get(("f", w, u), 0) for u, w in pairwise(c))


def gaps(e, n):
    routes = {(u, i, w): j for (u, w, _), (i, j) in e.items()}
    out = []
    for i in range(1, 80):
        u, w = 65180, 65171 if i % 2 else 65157
        j = routes.get((u, i, w))
        if not j or j > 80 or routes.get((w, j, u)) != i + 1:
            break
        out.append([("f", u, w), ("h", u, n[u, i]), ("f", w, u), ("h", w, n[w, j])])
    return out


def ordered(adj, labels, variation):
    # Solve all the equations again, now as dates. Leave room for each handling.
    costs = {k: 1024 + variation.get(q, 0) for q, k in labels.items()}
    assert min(costs.values()) > 0 and max(costs.values()) < 1536
    epoch = {}
    date = {}
    for root in sorted(adj):
        if root in epoch:
            continue
        epoch[root] = root
        date[root] = 0
        stack = [root]
        for x in stack:
            for y, c, h, s in adj[x]:
                dy = date[x] + s * (costs[c] + costs[h])
                if y not in epoch:
                    epoch[y] = root
                    date[y] = dy
                    stack.append(y)
                assert epoch[y] == root and date[y] == dy
    orders = []
    for u in HIGH:
        indices = sorted(i for a, i in epoch if a == u)
        for i, j in pairwise(indices):
            x, y = (u, i), (u, j)
            orders.append((epoch[x], epoch[y], date[x] - date[y] + 1536 * (j - i)))
    shifts = Counter()
    for _ in range(1 + len(set(epoch.values()))):
        changed = False
        for a, b, c in orders:
            if shifts[a] + c > shifts[b]:
                shifts[b] = shifts[a] + c
                changed = True
        if not changed:
            return
    raise AssertionError("No ordered dates")


def check(e, n, tie, length):
    labels, piv, adj = system(e, n)
    assert sum(k[0] == "f" for k in labels) == 34
    ordered(adj, labels, {})
    changes = list(vectors(labels, piv))
    gaps_here = gaps(e, n)
    assert len(gaps_here) == length
    for a, b in zip(
        gaps_here if tie is not None else gaps_here[:11],
        gaps_here[2:] if tie is not None else gaps_here[2:11],
    ):
        diff = Counter(labels[x] for x in a)
        diff.subtract(labels[x] for x in b)
        assert not reduce({k: v for k, v in diff.items() if v}, piv)

    def samples(v):
        return [sum(1024 + v.get(k, 0) for k in a) for a in gaps_here]

    def gap_change(v):
        return samples(v)[0] != samples(v)[1]

    shift = min((v for v in changes if gap_change(v)), key=len, default=None)
    if shift is not None:
        shift = {k: 64 * v for k, v in shift.items()}
        ordered(adj, labels, shift)
    else:
        diff = Counter(labels[x] for x in gaps_here[0])
        diff.subtract(labels[x] for x in gaps_here[1])
        assert not reduce({k: v for k, v in diff.items() if v}, piv)
    results = []
    for c, r in circuits(labels, piv):
        if r:
            z = min((v for v in changes if loopdiff(c, v)), key=len)
            ordered(adj, labels, z)
        results.append(int(not r))
    if tie is not None:
        sample = samples(shift or {})
        assert all(g == sample[i % 2] for i, g in enumerate(sample))
        # Difference of the two early gaps at U, using three waits at C alone.
        d, u, x = (2032, 2034, 2036) if tie == 1583 else (65178, 65180, 65176)

        def wait(a, b):
            return labels["h", 65183, tuple(sorted((a, b)))]

        residual = Counter(labels[k] for k in gaps_here[0])
        residual.subtract(labels[k] for k in gaps_here[1])
        residual[wait(d, u)] -= 2
        residual[wait(x, u)] += 1
        residual[wait(d, x)] += 1
        assert not reduce({k: v for k, v in residual.items() if v}, piv)
        z = {("f", 65271, 65266): 1, ("h", 65266, (tie,)): -1}
        assert z.keys() <= labels.keys()
        ordered(adj, labels, z)
        assert loopdiff([65169, 65174, 65173, 65266, 65271, 65264, 65169], z) == -1
    return "".join(map(str, results)), samples(shift or {})[:2]


def summary():
    result = {}
    counts = Counter()
    for name, i, e, n in records():
        counts[name.split("/")[0]] += sum(max(a, b) <= 80 for a, b in e.values())
        length = {"202/0": 58, "202/1": 60, "5/0": 26}[name]
        low = name == "5/0"
        p, s, c = (2045, 1941, 2039) if low else (65157, 65171, 65183)
        bits = []
        for j in range(1, length + 2):
            payers = set(n[65180, j])
            assert payers & {p, s} == {p if j % 2 else s}
            bits.append(int(c in payers))
        phase = [1, 1, 0, 0] if i in (1, 12) else [0, 0, 1, 1]
        first = next(j for j, b in enumerate(bits) if b != phase[j % 4])
        assert first == ((13 if low else 25) if i in (1, 12) else (15 if low else 23))
        tie = 1583 if low else 65271
        result[name, i] = [
            check(
                e,
                {x: fn(h) for x, h in n.items()},
                t,
                length,
            )
            for fn, t in (
                (lambda h: tuple(sorted(h)), tie),
                (lambda h: h[0], None),
                (lambda h: h[-1], None),
            )
        ]
        full, first, reverse = result[name, i]
        assert full == (
            ("000", [4160, 4032]) if name == "202/1" else ("001", [4160, 4096])
        )
        assert first == ("101", [4096, 4096])
        assert reverse == ("111" if name == "5/0" else "001", [4096, 4096])
    assert len(result) == 15 and counts == {"202": 13219, "5": 5899}
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for key, x in summary().items():
        print(key, x)
