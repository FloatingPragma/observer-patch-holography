"""Determine the two-arm response, then predict P's first changed receipt."""

from fractions import Fraction as F
from gzip import decompress
from itertools import product, groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "read.py"))
M = 65537


# S, P, L1, L2, T, R2, R1, added worker. Each tuple is cyclic.
def ports(added):
    return [
        (1, -1, -1),
        (2, 6, 0),
        (3, 1, -1),
        (4, 2, -1),
        (5, 3, 7 if added else -1),
        (4, -1, 6),
        (5, -1, 1),
    ] + ([(4, -1, -1)] if added else [])


def measured(row):
    turns = []
    for name in ("buyP", "buyT"):
        for j in (1, 4):
            w = bytes.fromhex(row[name][j])
            turns.append(F(sum(k < 3 for k in w), 3 * M))
    return turns


def infer(turns):
    # Neither terminal hands nor actual destination lists enter this step.
    a, b, c, d = turns
    e = F(32, M)
    lo, hi = max(b, c) - e, min(b, c) + e
    low = (a - e) * (d - e) - hi * hi
    high = (a + e) * (d + e) - lo * lo
    assert 0 < lo <= hi and 0 < low <= high
    k = (lo / high, hi / low)
    # Two equal three-contact paths are forced in the stated class.
    assert F(4, 21) + F(16, 341) < k[0] <= F(1, 4) <= k[1] < F(1, 8) + F(1, 7)

    def loss(diag):
        return F(9, 4) - (diag + e) / low, F(9, 4) - (diag - e) / high

    p, t = loss(d), loss(a)

    def single(bounds):
        u, v = bounds
        assert v < F(3, 8)
        if v < F(1, 3):
            assert u <= 0 <= v
            return False
        assert 0 < u <= F(1, 3) <= v
        return True

    assert single(p)
    return single(t), k, t


def normalize(row):
    ids = row["sites"]
    n = len(ids)
    assert (
        ids
        == {
            2: [49, 8, 161, 166, 165, 10, 15, 188],
            202: [19, 8, 21, 38, 23, 10, 3, 40],
        }[row["level"]][:n]
    )
    assert n in (7, 8) and row["sink"] not in ids
    d = [[(ids + [row["sink"]]).index(v) for v in line] for line in row["doors"]]
    slots = []
    starts = []
    for i, ring in enumerate(ports(n == 8)):
        r = d[i].index(ring[0])
        assert tuple(v if v < n else -1 for v in d[i][r:] + d[i][:r]) == ring
        starts.append(r)
        incoming = sorted([ids[v] for v in ring if v >= 0], reverse=row["priority"])
        assert row["incoming"][i] == incoming + [-1] * (3 - len(incoming))
        slots.append({ids.index(v): k + 3 for k, v in enumerate(incoming)})
    return (d, slots), starts


def observation(row, observer):
    # Each endpoint needs only its own local door registration.
    i = observer
    peers = [row["sites"].index(v) for v in row["incoming"][i] if v >= 0]
    anchor = row["doors"][i].index(row["sites"][2 if i == 1 else 5])
    return tuple(
        bytes(
            peers[v - 3] if v >= 3 else 8 + (v - anchor) % 3
            for v in bytes.fromhex(words[i])
        )
        for words in row["pulses"]
    )


def prompts(doors, initial):
    # Each grant has one moving surplus. Stop when the collector is paid.
    h = list(initial)
    p, t = [], []
    for _ in range(128):
        v = 1
        read = {1: bytearray(), 4: bytearray()}
        while v >= 0:
            k = h[v]
            if v in read:
                read[v].append(8 + k)
            h[v] = (k + 1) % 3
            u = doors[v][k]
            if u in read:
                read[u].append(v)
            v = u
        p.append(bytes(read[1]))
        t.append(bytes(read[4]))
    return tuple(p), tuple(t)


def signals(doors, initial):
    # Each of S's first 1000 visits pays all three doors. It has no other neighbour.
    h = list(initial)
    q = [0] * len(h)
    even = (1, 3, 5, 7) if len(q) == 8 else (1, 3, 5)
    trace = []
    for _ in range(256):
        pair = [0, 0]
        for i in (2, 4, 6):
            count, q[i] = q[i], 0
            assert count <= 3
            for _ in range(count):
                u = doors[i][h[i]]
                h[i] = (h[i] + 1) % 3
                if u >= 0:
                    q[u] += 1
                if u == 1:
                    pair[int(i == 6)] += 1
        q[1] += 1
        trace.append(tuple(pair))
        for i in even:
            count, q[i] = q[i], 0
            assert count <= 3
            for _ in range(count):
                u = doors[i][h[i]]
                h[i] = (h[i] + 1) % 3
                if u > 0:
                    q[u] += 1
    return trace


def contrast(a, b):
    assert len(a) == len(b) == 256
    return next(
        ((j, u, v) for j, (u, v) in enumerate(zip(a, b, strict=True), 1) if u != v),
        None,
    )


def trace(row):
    incoming = row["incoming"][1]
    who = [3 + incoming.index(row["sites"][i]) for i in (0, 2, 6)]
    result = []
    for flag, group in groupby(bytes.fromhex(row["free"][1]), lambda k: k >= 3):
        if flag:
            vs = list(group)
            assert vs.count(who[0]) == 1 and len(vs) == len(set(vs))
            result.append((vs.count(who[1]), vs.count(who[2])))
            if len(result) == 256:
                return result
    raise AssertionError("payer ended early")


def catalogue():
    labels = {}
    root, more = ports(False), ports(True)
    for start in product(range(3), repeat=7):
        pa, ta = prompts(root, start)
        for leaf in range(3):
            pb, tb = prompts(more, (*start, leaf))
            labels.setdefault((pa, pb), []).append((ta, tb, start, leaf))
    return labels


def replay(row):
    graph, rot = normalize(row)
    first = row["first"]
    n = len(rot)
    assert len(first) == n and all(k in range(3) for k in first)

    def pay(i, amount, h, lane, words):
        stock = [0] * n
        stock[i] = amount
        return R["settle"](row, graph, stock, h, lane, list(map(bytes.fromhex, words)))[
            :2
        ]

    h, lane = first, 0
    assert len(row["pulses"]) == 128
    for pulse in row["pulses"]:
        h, lane = pay(1, 1, h, lane, pulse)
    for key, i, amount in (("buyP", 1, M), ("buyT", 4, M), ("free", 0, 3000)):
        pay(i, amount, first, 0, row[key])
    return tuple((k - r) % 3 for k, r in zip(first, rot, strict=True))


def difference(a, b):
    return bytes(
        3 * ((v & 1) - (u & 1) + 1) + (v >> 1) - (u >> 1) + 1
        for u, v in zip(a, b, strict=True)
    )


def compressed(trace):
    return bytes(i + 2 * j for i, j in trace)


def exhaustive(index):
    # Post-test question. For which observables do indistinguishable
    # preparations necessarily give the same prediction?
    data = {}
    for (pa, pb), group in index.items():
        for ta, tb, s, f in group:
            a = signals(ports(False), s)
            b = signals(ports(True), (*s, f))
            c = contrast(a, b)
            assert c is not None
            u, v = compressed(a), compressed(b)
            data[(*s, f)] = ((pa, pb, ta, tb), c, difference(u, v), (u, v))
    assert len(data) == 6561
    labels = {x[1] for x in data.values()}
    assert len(labels) == 197 and max(c[0] for c in labels) == 76

    def partition(d, n):
        groups = {}
        for key, (records, *_) in data.items():
            label = tuple(x[:n] for x in records[:d])
            groups.setdefault(label, []).append(key)
        return groups.values()

    base = partition(1, 128)
    assert len(base) == 1296 and all(len({data[u][1] for u in g}) > 1 for g in base)
    for d, target, classes, unresolved in ((2, 43, 3888, 891), (4, 34, 5184, 639)):
        groups = partition(d, 128)
        assert len(groups) == classes
        assert sum(len({data[u][3] for u in g}) > 1 for g in groups) == unresolved
        for g in groups:
            assert len({data[u][1:3] for u in g}) == 1

        # One shorter prefix fails, which also excludes every shorter prefix.
        assert all(len({data[u][1:3] for u in g}) == 1 for g in partition(d, target))
        for field in (1, 2):
            assert any(
                len({data[u][field] for u in g}) > 1 for g in partition(d, target - 1)
            )

        def resolves(cut, groups=groups):
            for g in groups:
                seen = {}
                for start in g:
                    pair = data[start][3]
                    if seen.setdefault(pair[0][:cut], pair) != pair:
                        return False
            return True

        stop = 9 if d == 2 else 4
        assert resolves(stop) and not resolves(stop - 1)
    # Same two settings except for the opening door at the added worker.
    for d, count, base, early, late in (
        (2, 42, (1, 2, 2, 1, 0, 1, 1), 75, 51),
        (4, 33, (0, 1, 1, 1, 0, 0, 0), 62, 48),
    ):
        x, y = data[(*base, 1)], data[(*base, 2)]
        assert all(
            a[:count] == b[:count] for a, b in zip(x[0][:d], y[0][:d], strict=True)
        )
        assert (x[1][0], y[1][0]) == (early, late)


def forecasts(index, a, b):
    pos = index[observation(a, 1), observation(b, 1)]
    ta, tb = observation(a, 4), observation(b, 4)
    matches = []
    changes = set()
    predictions = set()
    alternatives = set()
    for x, y, s, f in pos:
        left = signals(ports(False), s)
        right = signals(ports(True), (*s, f))
        changes.add(contrast(left, right))
        u, v = compressed(left), compressed(right)
        predictions.add(difference(u, v))
        alternatives.add((u, v))
        if x == ta and y == tb:
            matches.append((s, f))
    assert matches
    (answer,) = changes
    (delta,) = predictions
    return answer, delta, matches, alternatives


def check():
    rows = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    index = catalogue()
    exhaustive(index)
    results = {}
    for (level, seed, priority), a, b in zip(
        product((2, 202), range(1477, 1485), (False, True)),
        rows[::2],
        rows[1::2],
        strict=True,
    ):
        for wanted, row in enumerate((a, b)):
            assert (row["level"], row["seed"], row["priority"]) == (
                level,
                seed,
                priority,
            )
            added, k, t = infer(measured(row))
            assert added == bool(wanted)
            assert F(247, 1000) < k[0] and k[1] < F(253, 1000)
            assert (F(327, 1000) if added else F(-8, 1000)) < t[0]
            assert t[1] < (F(340, 1000) if added else F(8, 1000))
        answer, delta, matches, alternatives = forecasts(index, a, b)
        # Only after prediction read the held-out P signal books and check
        # the apparatus, initial settings and every other observer's tape.
        left, right = trace(a), trace(b)
        assert answer == contrast(left, right)
        u, v = compressed(left), compressed(right)
        assert difference(u, v) == delta
        assert {y for x, y in alternatives if x[:9] == u[:9]} == {v}
        assert results.setdefault((level, seed), answer) == answer
        s = replay(a)
        h = replay(b)
        assert len(s) == 7 and len(h) == 8 and h[:7] == s
        assert (s, h[-1]) in matches
    answers = list(results.values())
    assert [a[0] for a in answers] == [
        20,
        30,
        43,
        52,
        39,
        45,
        20,
        57,
        25,
        43,
        38,
        13,
        31,
        29,
        14,
        16,
    ]
    assert all(sum(v) - sum(u) == 1 for _, u, v in answers)
    assert (
        "".join("L" if v[0] > u[0] else "R" for _, u, v in answers)
        == "LRLRRRRRLLLLRRRL"
    )
    print(
        "16 pairs, two intake orders. All words, first changes and 256 signed count differences agree."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
