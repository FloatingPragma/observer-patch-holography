"""Pair separation filter on the Level 0 panel from the seven-party certificates."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def capacity(g, a, b, cuts):
    """Pair max flow and matching residual cut."""
    c = g.copy()
    adj = {u: [v for i, v in g if i == u] for u, w in g}
    value = 0
    while True:
        tree = {a: None}
        visit = [a]
        for s in visit:
            for t in adj[s]:
                if t not in tree and c[s, t]:
                    tree[t] = s
                    visit.append(t)
        if b not in tree:
            assert value == sum(
                w for (s, t), w in g.items() if s in tree and t not in tree
            )
            cuts[sum(1 << i for i in tree)] = value
            return value
        t = b
        while t != a:
            s = tree[t]
            c[s, t] -= 1
            c[t, s] += 1
            t = s
        value += 1


def check():
    book = json.loads((HERE.parent / "cuts" / "receipts.json").read_text())
    g = Counter()
    for u, _, _, kind, v, *_ in book["entries"]:
        if kind == "credit":
            g[u, v] += 1
            g[v, u] += 1
    assert len(g) == 92 and sum(g.values()) == 258
    sites = sorted({a for a, b in g})
    cuts = {}
    flow = {(a, b): capacity(g, a, b, cuts) for a, b in combinations(sites, 2)}
    print(Counter(flow.values()))
    import runpy

    code = runpy.run_path(str(HERE.parent / "cuts" / "verify.py"))
    table = code["tables"](code["contacts"](book))
    rows = json.loads((HERE / "proof.json").read_text())
    low = {}
    for row in rows:
        h = [0] + row["vector"]
        h += h[::-1]
        for a, b in combinations(range(7), 2):
            assert min(v for i, v in enumerate(h) if ((i >> a) ^ (i >> b)) & 1) == min(
                h[1 << a], h[1 << b]
            )
        nhigh = 5 if row["ray"] == 110 else 4
        for k, v in enumerate(h):
            key = (
                nhigh,
                (k >> (7 - nhigh)).bit_count(),
                (k & ((1 << (7 - nhigh)) - 1)).bit_count(),
            )
            low[key] = min(v, low.get(key, v))
    for lo, hi in [(1, 2), (2, 3)]:
        need = 5 if hi == 2 else 4
        for scale in range(1, max(flow.values()) // hi + 1):

            def grow(previous, wanted):
                if len(previous) == wanted:
                    yield previous
                    return
                for p in sites:
                    if p in previous:
                        continue
                    if len(previous) and len(previous) != need and p <= previous[-1]:
                        continue
                    if all(
                        flow[tuple(sorted([q, p]))]
                        == scale * (hi if len(previous) < need else lo)
                        for q in previous
                    ):
                        yield from grow(previous + [p], wanted)

            choices = list(grow([], 7))
            kept = []
            for c in choices:
                H = sum(1 << x for x in c[:need])
                L = sum(1 << x for x in c[need:])
                if all(
                    w >= scale * low[need, (k & H).bit_count(), (k & L).bit_count()]
                    for k, w in cuts.items()
                ):
                    kept.append(c)
            import numpy as np

            def hist(values):
                return sorted(list(values[1:]) + list(values[:0:-1]))

            target = [
                sorted([scale * x for x in r["vector"]] * 2)
                for r in rows
                if (r["ray"] == 110) == (need == 5)
            ]

            def vector(a):
                # The table uses eight pins. Minimize over both choices of
                # the extra pin while the seventh requested terminal stays outside.
                spare = next(t for t in sites if t not in a)
                costs = table(tuple(a[:6] + [spare, a[6]]))[0]
                return np.minimum(costs[:64], costs[64:])

            survivors = [a for a in kept if hist(vector(a)) in target]
            expected = {
                (1, 2): (2688, 293),
                (1, 4): (7056, 1975),
                (2, 2): (22050, 1349),
            }
            assert (len(choices), len(kept)) == expected.get((lo, scale), (0, 0))
            assert not survivors
            print(lo, hi, scale, len(choices), len(kept), len(survivors), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
