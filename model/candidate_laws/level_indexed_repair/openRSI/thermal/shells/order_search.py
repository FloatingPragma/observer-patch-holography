"""Screen the eight loads for opposite order reversals. See TWO_ORDERS.md."""

from collections import Counter, defaultdict
from itertools import combinations
import json
import bz2
import runpy
from pathlib import Path

F = runpy.run_path(str(Path(__file__).resolve().with_name("listener.py")))
A = F["A"]
R = A["R"]
sink, links, hand, _, loads, menu, _ = R["A"]["load"]()
_, _, _, _, pre, tests = json.loads(bz2.decompress(A["FILE"].read_bytes()))[0]


def prep():
    slots = {u: sorted(v for v in links[u] if v in links) for u in links}
    state = {u: [int(u not in loads), hand[u], 0] for u in links}
    base = {u: {u} if u % 2 == 0 else set() for u in links}

    for group, log in zip(
        [menu["low"]] + [Counter(g) for g in R["common"]()], pre, strict=True
    ):
        for u, n in group.items():
            state[u][0] += n
        line = {u: bytes.fromhex(w) for u, w in log}
        idx = Counter()
        future = defaultdict(list)
        while line:
            ok = False
            for u in list(line):
                i = idx[u]
                x = line[u][i] % 8
                if x < 3:
                    v = links[u][x]
                    state[u][0] -= 1
                    state[u][1] = (x + 1) % 3
                    if v != sink:
                        future[u, v].append(base[u].copy())
                else:
                    v = slots[u][x - 3]
                    if not future[v, u]:
                        continue
                    base[u] |= future[v, u].pop(0)
                    state[u][0] += 1
                idx[u] += 1
                ok = True
                if idx[u] == len(line[u]):
                    del line[u]
            assert ok
        assert not any(future.values())
    assert all(0 <= v[0] <= 1 for v in state.values())
    missing = {u for u, v in state.items() if not v[0]}
    return {u: v[1] for u, v in state.items()}, missing, base


hand0, missing, base = prep()
assert len(missing) == 59 and 4025 not in missing


def simulate(arm, N=20, K=4025, budget=None):
    assert set(arm) <= missing
    vacant = missing - set(arm)
    jobs = {K: budget or 3 * N}
    turns = hand0.copy()
    events = []
    for t in range(2 * N):
        row = []
        keep = Counter()
        for u, n in jobs.items():
            if u % 2 == (K + t) % 2:
                for _ in range(min(3, n)):
                    p = turns[u]
                    turns[u] = (p + 1) % 3
                    v = links[u][p]
                    row.append((u, v))
                    n -= 1
                    if v == sink:
                        continue
                    if v in vacant:
                        vacant.remove(v)
                    else:
                        keep[v] += 1
            if n:
                keep[u] += n
        events.append(row)
        jobs = keep
    return events


def census(events):
    bits = {}
    first = defaultdict(dict)
    count = Counter()
    for row in events:
        for u, v in row:
            count[u] += 1
            if v == sink:
                continue
            inp = bits.setdefault(u, base[u].copy())
            got = bits.setdefault(v, base[v].copy())
            for b in inp - got:
                first[v][b] = count[v]
            got.update(inp)
    return first


def cross(a, b):
    opp = defaultdict(list)
    for u in a.keys() & b.keys():
        s = a[u].keys() & b[u].keys()
        for i, j in combinations(s, 2):
            d = a[u][i] - a[u][j]
            e = b[u][i] - b[u][j]
            if d * e < 0:
                opp[(i, j) if d < 0 else (j, i)].append(u)
    return [
        (i, j, u, v)
        for (i, j), r in opp.items()
        if i < j
        for u in r
        for v in opp.get((j, i), [])
    ]


def panel(group=(4230, 4646, 4650), N=20):
    return {
        arm: census(simulate(arm, N))
        for i in range(len(group) + 1)
        for arm in combinations(group, i)
    }


def cutpatterns(tabs):
    by = defaultdict(list)
    for i, tab in enumerate(tabs.values()):
        for u, items in tab.items():
            for a, info in items.items():
                by[a].append((i, u, info))
    rep = {}
    for a in by:
        rep.setdefault(tuple(by[a]), a)
    return (
        {
            i: {
                u: {a: info for a, info in items.items() if a in keep}
                for u, items in tab.items()
            }
            for keep in [set(rep.values())]
            for i, tab in tabs.items()
        },
        len(by),
        len(rep),
    )


def check():
    for n in (20, 30):
        tabs = panel(N=n)
        small, labels, patterns = cutpatterns(tabs)
        count = sum(len(cross(a, b)) for a, b in combinations(small.values(), 2))
        print("turns, labels, patterns, reversals", n, labels, patterns, count)
        assert (labels, patterns, count) == ((221, 32, 0) if n == 20 else (236, 52, 83))
        if n == 30:
            assert (3834, 5546, 4437, 4429) in cross(tabs[4650,], tabs[4646,])
            pairs = cross(tabs[4230, 4650], tabs[4646, 4650])
            assert {(4232, 5546, u, 4433) for u in (4650, 4652)} <= set(pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
