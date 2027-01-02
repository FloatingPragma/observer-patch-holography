"""Test clock transfer across launch instructions, keeping origins separate."""

from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DOOR = run_path(str(HERE / "doors.py"))
OUT = run_path(str(HERE / "outer_payers.py"))
ARRIVAL = run_path(str(HERE / "paired_arrival/read.py"))
EXCLUDE = (2036, 1995, 1998)


def read(chart, at, books, old=False):
    sites = set(books) - {at[x] for x in EXCLUDE}
    if old:
        sites -= {at[x] for x in OUT["MORE"]}
    assert len(sites) == (12 if old else 15)
    sent, got, waits, _ = ARRIVAL["ledger"](chart, books, sites, 80)
    e = ARRIVAL["matched"](sent, got)
    # Every internal delivery appears at both ends on the complete books.
    for u in sites:
        for slot, v in enumerate(chart[u][0]):
            if v in sites:
                assert books[u].count(slot) == books[v].count(3 + chart[v][1].index(u))
    return e, waits


def returns(at, e, n):
    u, p, s = (at[x] for x in (2034, 2045, 1941))
    paths = {(u, i, v): j for (u, v, _), (i, j) in e.items()}
    assert len(paths) == len(e)
    gaps = []
    for i in range(1, 80):
        a, b = (p, s) if i % 2 else (s, p)
        j = paths.get((u, i, b))
        if j is None or paths.get((b, j, u)) != i + 1:
            break
        assert set(n[u, i]) & {p, s} == {a} and set(n[u, i + 1]) & {p, s} == {b}
        gaps.append((("h", u, n[u, i]), ("f", u, b), ("h", b, n[b, j]), ("f", b, u)))
    return gaps


def ordered(row, change):
    """Construct exact dates on the matched network, retaining all intake orders."""
    labels, _, adj, gaps = row
    costs = {j: 1024 + change.get(k, 0) for k, j in labels.items()}
    assert min(costs.values()) > 0 and max(costs.values()) < 1536
    comp = {}
    date = {}
    for root in sorted(adj):
        if root in comp:
            continue
        comp[root] = root
        date[root] = 0
        queue = [root]
        for x in queue:
            for y, c, h, s in adj[x]:
                val = date[x] + s * (costs[c] + costs[h])
                if y not in comp:
                    date[y] = val
                    comp[y] = root
                    queue.append(y)
                assert date[y] == val and comp[y] == root
    stations = defaultdict(list)
    for u, i in sorted(comp):
        stations[u].append(i)
    bounds = []
    for u, entries in stations.items():
        for a, b in pairwise(entries):
            x, y = (u, a), (u, b)
            bounds.append((comp[x], comp[y], date[x] - date[y] + 1536 * (b - a)))
    origins = Counter()
    for _ in range(len(set(comp.values())) + 1):
        dirty = False
        for x, y, d in bounds:
            if origins[y] < origins[x] + d:
                origins[y] = origins[x] + d
                dirty = True
        if not dirty:
            return [sum(costs[labels[k]] for k in g) for g in gaps]
    raise AssertionError("Intake order fails")


def equal(labels, piv, a, b):
    diff = Counter(labels[k] for k in a)
    diff.subtract(labels[k] for k in b)
    return not DOOR["reduce"]({k: v for k, v in diff.items() if v}, piv)


def pooled(rows):
    # Share the duration variables only after eliminating dates in each trial.
    labels, piv = {}, {}
    for local, equations, _, gaps in rows:
        relabel = {i: labels.setdefault(k, len(labels)) for k, i in local.items()}
        for r in equations.values():
            reduced = DOOR["reduce"]({relabel[i]: v for i, v in r.items()}, piv)
            if reduced:
                piv[max(reduced)] = reduced
    a, b = gaps[:2]
    if equal(labels, piv, a, b):
        return None

    def contrast(v):
        return sum(v.get(k, 0) for k in a) - sum(v.get(k, 0) for k in b)

    change = min((v for v in DOOR["vectors"](labels, piv) if contrast(v)), key=len)
    pair = None
    for row in rows:
        times = ordered(row, change)
        if pair is None:
            pair = times[:2]
        assert pair[0] != pair[1] and all(t == pair[i % 2] for i, t in enumerate(times))
    return pair


def missing(at, data):
    e, n = data
    row = (*DOOR["system"](e, n), returns(at, e, n))
    labels, piv, _, gaps = row
    ordered(row, {})
    # Compare complete spans from P to P. A cycle uses four gaps.
    for change in DOOR["vectors"](labels, piv):
        times = [sum(change.get(k, 0) for k in g) for g in gaps]
        spans = [sum(times[i : i + 4]) for i in range(0, len(times) - 3, 2)]
        if len(set(spans)) > 1:
            ordered(row, change)
            return tuple(4 * 4096 + t for t in spans[:3])
    for i in range(2, len(gaps) - 3, 2):
        assert equal(labels, piv, sum(gaps[:4], ()), sum(gaps[i : i + 4], ()))
    return None


def lifetime(at, chart, books, level, plan):
    """Count issues on U's own clock. Stop after the first loss of alternation."""
    if plan not in ("-", "1", "2", "3", "4"):
        return
    u, p = at[2034], at[2045]
    word = books[u]
    code = 3 + chart[u][1].index(p)
    marks = [j for j, x in enumerate(word) if x == code]
    counts = [sum(x < 3 for x in word[a + 1 : b]) for a, b in pairwise(marks[:15])]
    assert len(counts) == 14
    if plan == "-":
        assert counts == [3] * 14
        return
    n = int(plan)
    stop = ((12, 13, 12, 13) if level == 202 else (8, 7, 8, 7))[n - 1]
    assert counts[:n] == [3] * n
    assert counts[n : stop - 1] == [4, 2] * ((stop - 1 - n) // 2)
    assert counts[stop - 1 :] == [3] * (15 - stop)
    return (stop - 1 - n) // 2


def summary():
    matches = Counter()
    tests = defaultdict(dict)
    copies = {}
    old = {}
    seen = {}
    for (level, rev, flip, plan), chart, at, books in OUT["load"]():
        group = (level, rev)
        key = (level, rev, plan)
        data = read(chart, at, books)
        lifetime(at, chart, books, level, plan)
        if flip:
            base, original = copies.pop(key)
            assert data == base
            for u in books.keys() - {at[x] for x in EXCLUDE}:
                assert OUT["P"]["reverse_intakes"](original[u]) == books[u]
            continue
        copies[key] = data, books
        e, n = data
        matches[group] += len(e)
        g = returns(at, e, n)
        expected = (
            58 + 2 * rev if level == 202 else 26 + 2 * (plan in ("12", "23", "34"))
        )
        assert len(g) == expected
        assert seen.setdefault(group, g[:2]) == g[:2]
        u, p, s, c, b, a = (at[x] for x in (2034, 2045, 1941, 2039, 1942, 2020))
        assert [t[2] for path in g[:2] for t in path if t[0] == "h"] == [
            tuple(sorted(t)) for t in ((p, c), (u, b), (s,), (u, a))
        ]

        labels, piv, adj = DOOR["system"](e, n)
        row = tests[group][plan] = labels, piv, adj, g
        assert ordered(row, {}) == [4096] * len(g)
        assert all(equal(labels, piv, a, b) for a, b in zip(g, g[2:]))
        assert equal(labels, piv, g[0], g[1]) == (
            group == (202, False) and plan in ("12", "23", "34")
        )
        if plan == "3":
            old[group] = missing(at, read(chart, at, books, old=True))
    assert not copies and len(tests) == 3
    assert matches == {(5, False): 10794, (202, False): 12216, (202, True): 12210}
    assert old == {
        (5, False): (16386, 16386, 16387),
        (202, False): None,
        (202, True): (16384, 16384, 16385),
    }
    results = {}
    for group, rows in tests.items():
        assert len(rows) == 12
        singles = pooled([rows[k] for k in "1234"])
        pair = pooled([rows["1"], rows["12"]])
        joint = pooled(list(rows.values()))
        assert singles == ([4095, 4097] if group[1] else [4096, 4097])
        assert joint == ([4097, 4096] if group[1] else None)
        assert (pair is None) == (joint is None) == (not group[1])
        results[group] = matches[group], singles, pair, joint, old[group]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for placement, values in summary().items():
        print(placement, values)
