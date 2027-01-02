"""Transfer dates across identical local prefixes on the DRIFT panel."""

from collections import defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "drift.py"))
P, F = D["P"], D["F"]


def before(edges, first, last):
    seen = {last}
    stack = [last]
    while stack:
        for p in edges[stack.pop()]:
            if p not in seen:
                stack.append(p)
                seen.add(p)
    return first in seen


def controls(short, long):
    a, x, ea, sa = short
    b, y, eb, sb = long
    # Receipt j is entry 2j-1 at both endpoints. Check opposite paths.
    for u, n, side in ((19, 31, 0), (40, 37, 1)):
        assert bytes.fromhex(sa[side])[:n] == bytes.fromhex(sb[side])[:n]
        assert a[u][:n] == b[u][:n] and a[u][n - 1] > 0
        assert sum(v > 0 for v in a[u][:n]) == (n + 1) // 2
    assert before(ea, (40, 37), (19, 31)) and before(eb, (19, 31), (40, 37))
    assert x[0][:14] == y[0][:14]
    assert x[0][13:16] == [135, 138, 141] and y[0][13:16] == [135] * 3
    assert (x[1][18], y[1][18]) == (135, 138)
    # Even the full marks at 19 agree up to receipt 14. Its date separates
    # two postings with the same pulse number but reversed within-pulse ranks.
    assert before(ea, (10, 118), (19, 27)) and before(eb, (19, 27), (10, 110))
    for row, m in ((a[10][:118], 9), (b[10][:110], 4)):
        assert row.count(23) == 15 and row[::-1].index(23) == m


def check():
    data = F["R"]["read"](HERE / "drift.json.gz", D["DIGEST"])
    assert [k for k, *_ in data] == [[p, 0, 0, 1, 113, 118] for p in (False, True)]
    graph = defaultdict(set)
    fixed, trie = {}, {}
    for key, *rows in data:
        assert [q[0] for q in rows] == [
            [a, x, 10, y] for x, y in D["PANELS"] for a in (3, 21)
        ]
        cases = {}
        for (a, x, _, y), start, (words, raw) in rows:
            assert start == [121, 122]
            F["audit"](words, key[0], F["clip"](raw, start))
            w = P["B"]["P"]["decode"](words, key[0])
            edges, order = P["graph"](w)
            cases[a, x, y] = w, raw, edges, words
            node = {}
            for u, row in w.items():
                prev = -u  # distinct roots for each observer
                j = k = 0
                for i, v in enumerate(row, 1):
                    j += v > 0
                    k += v == 23
                    bit = u == 19 and v > 0 and j > 1 and raw[0][j - 1] != raw[0][j - 2]
                    prev = node[u, i] = trie.setdefault((prev, v, bit), len(trie))
                    if u == 40 or (u == 10 and v == 23):
                        assert u != 40 or j == k
                        t = 48 * k - (24 - (v <= 0) if u == 40 else 0)
                        assert fixed.setdefault(prev, t) == t
                    elif u == 10:
                        low, high = (k, 0), (k, 1)
                        fixed[low], fixed[high] = 48 * k, 48 * k + 24
                        graph[prev].add(low)
                        graph[high].add(prev)
            for e in order:
                graph[node[e]].update(node[p] for p in edges[e])
        controls(cases[21, 40, 120], cases[21, 160, 480])

    order = list(TopologicalSorter(graph).static_order())
    assert len(order) == 19999
    scale = len(order) + 1
    times, depth = {}, {}
    for e in order:
        depth[e] = 1 + max((depth[p] for p in graph[e]), default=0)
        base = max((times[p] // scale for p in graph[e]), default=0)
        times[e] = scale * fixed[e] if e in fixed else scale * base + depth[e]
        assert all(times[p] < times[e] for p in graph[e])
    print(len(trie), "prefixes,", len(order) - len(trie), "bounds,", scale, "scale")
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
