"""Price new marks in the 104 contrast and test returns at the same observer."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from itertools import accumulate, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parents[1] / "phase_marks/enclosed.py"))
T = E["T"]
B = run_path(str(HERE / "both.py"))


def graph(w):
    edges = {}
    sent = {}
    for u, row in w.items():
        counts = Counter()
        for k, v in enumerate(row, 1):
            edges[u, k] = [(u, k - 1)] if k > 1 else []
            counts[v] += 1
            if v < 0 and -v in w:
                sent[u, -v, counts[v]] = (u, k)
    for u, row in w.items():
        counts = Counter()
        for k, v in enumerate(row, 1):
            if v > 0:
                counts[v] += 1
                edges[u, k].append(sent.pop((v, u, counts[v])))
    assert not sent
    order = list(TopologicalSorter(edges).static_order())
    return edges, order


def cuts(w):
    edges, order = graph(w)
    peer = {}
    ticks = 0
    lo = {}
    hi = dict.fromkeys(order, len(w[10]) + 1)
    for e in order:
        if e[0] == 40 and w[40][e[1] - 1] > 0:
            ticks += 1
        peer[e] = ticks if e[0] == 40 else max((peer[p] for p in edges[e]), default=0)
        lo[e] = e[1] if e[0] == 10 else max((lo[p] for p in edges[e]), default=0)
    for e in order[::-1]:
        if e[0] == 10:
            hi[e] = e[1]
        for p in edges[e]:
            hi[p] = min(hi[p], hi[e])
    return tuple(
        (peer[19, k], lo[19, k], hi[19, k]) for k, v in enumerate(w[19], 1) if v > 0
    )


def contrast():
    panel = T["load"](T["EX"] / "two_readings.json.gz", T["PANEL"])
    drives = T["load"](E["SKY"] / "drives.json.gz", T["DRIVES"])
    counts = Counter()
    for record, q in zip(panel, drives, strict=True):
        if record[2] != record[3]:
            continue
        w = T["decode"](record, q[3])
        labels = E["read"](w[10])
        assert len(labels) == 185 and len(set(labels)) == 183
        assert labels[0] not in labels[1:]
        data = cuts(w)
        marks = [p for p, _, _ in data]
        shift = int(record[0])
        assert marks == [0, 4, 4, 7, 10, 10, 13, 16, 16, 19]
        assert [i for _, i, _ in data] == [4, 35, 46, 66, 93, 104, 123, 150, 162, 181]
        assert [i for _, _, i in data] == [49 + shift] * 2 + [107] * 3 + [165] * 3 + [
            186
        ] * 2
        assert w[19][1:19] == w[19][1:7] * 3
        counts[shift] += 1
    assert counts == {0: 72, 1: 72}
    # Check the stronger of the two priority constraints at both endpoints.
    for delta in [0, Q(1, 10)]:
        h = 49 - 2 * delta
        gaps = {4: delta, 3: Q(77, 4), 0: 12 + delta}
        times = list(accumulate((gaps[b - a] for a, b in pairwise(marks)), initial=0))
        for t, (_, lower, upper) in zip(times, data, strict=True):
            if upper == 50:
                upper = 49
            assert lower <= h + t and (upper == 186 or h + t <= upper)
            if delta:
                assert lower < h + t and (upper == 186 or h + t < upper)
        assert times[-1] == Q(529, 4) + 4 * delta
    assert (times[7] - times[1]) / times[-1] == Q(2024, 2653)
    assert times[-1] * Q(184, 185) == Q(122038, 925) < 132
    print("104 contrast", counts, "span and 2-8 share", times[-1], Q(2024, 2653))


W = run_path(str(HERE / "warning.py"))
BLOCKS = {(3, 10): 116, (3, 38): 66, (21, 10): 86, (21, 38): 36}


def verify_prefix(run, rev, stride, origin):
    # Compare only marked dates. Carry their maximum down every edge.
    w = B["P"]["decode"](run.report()[0], rev)
    edges, order = graph(w)
    raw = run.raw[0]
    assert all(0 <= b - a <= 3 for a, b in pairwise(raw))
    dates = iter(
        accumulate((385 if a < b else 242 for a, b in pairwise(raw)), initial=0)
    )
    bound = {}
    for u, i in order:
        key = u, i
        prior = max((bound[p] for p in edges[key]), default=-(10**6))
        if u == 10 or (u == 19 and w[u][i - 1] > 0):
            target = i * stride - origin if u == 10 else next(dates)
            assert prior < target
            bound[key] = target
        else:
            bound[key] = prior
    return {u: bound[u, len(w[u])] for u in w}


def cycles():
    data = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    for key, opening, *cases in data:
        rev = key[0]
        for (u, v), m in BLOCKS.items():
            head, period, *_ = W["CASES"][u, v]
            stride, origin = Q(3476, m), 242 if u == 3 else 121

            def run(n):
                return W["Replay"](opening, rev, u, n, v, n)

            # Saturated prefixes differ by one repeat of the same block.
            prev = None
            wsites = tuple(W["D"])
            last = {}
            for k in range(3):
                r = run(16 + 40 * k).run(head + k * period)
                assert all(r.full.values())
                times = verify_prefix(r, rev, stride, origin)
                if prev is not None:
                    assert (r.hand, r.lane, r.stock) == (
                        prev.hand,
                        prev.lane,
                        prev.stock,
                    )
                    assert all(
                        [x + 12 for x in prev.known[s]] == r.known[s] for s in wsites
                    )
                    assert len(r.words[10]) - len(prev.words[10]) == m
                    assert len(r.raw[0]) - len(prev.raw[0]) == 12
                    assert r.raw[0][-1] - prev.raw[0][-1] == 12
                    if k == 2:
                        assert all(times[s] == last[s] + 3476 for s in wsites)
                        part = {
                            s: bytes(r.words[s][len(prev.words[s]) :]).hex()
                            for s in wsites
                        }
                        block = B["P"]["decode"]([part[s] for s in wsites], rev)
                        assert len(cuts(block)) == 12
                        assert any(i for _, i, _ in cuts(block))
                        assert any(j <= m for _, _, j in cuts(block))
                prev, last = r, times
            for n in (20, 40, 60, 80):
                r = run(n).finish()
                assert [r.report()[0], r.report()[1]] == next(
                    c[1:] for c in cases if c[0] == [u, n, v, n]
                )
                verify_prefix(r, rev, stride, origin)


def panels():
    groups = defaultdict(set)
    counts = Counter()
    for amount, (name, digest) in B["PANELS"].items():
        for key, *rows in B["F"]["R"]["read"](HERE / (name + ".json.gz"), digest):
            for (u, x, v, y), start, (words, raw) in rows:
                if x != y:
                    continue
                books = B["P"]["decode"](words, key[0])
                order = cuts(books)
                marks = [a - start[1] for a in raw[0]]
                n = len(marks)
                assert all(
                    max(0, j) == i for j, (i, _, _) in zip(marks, order, strict=True)
                )
                changes = [b - a for a, b in pairwise(marks)]
                assert set(changes) <= {0, 1, 2, 3}
                assert sum(g > 0 for g in changes) == n // 3
                price = list(
                    accumulate((385 if g else 242 for g in changes), initial=0)
                )
                assert price[-1] + 242 == 869 * n // 3
                unit = Q(3476, BLOCKS[u, v])
                lo = max(
                    i * unit - t for t, (_, i, _) in zip(price, order, strict=True) if i
                )
                hi = min(
                    j * unit - t
                    for t, (_, _, j) in zip(price, order, strict=True)
                    if j <= len(books[10])
                )
                assert lo < (242 if u == 3 else 121) < hi
                groups[u, v].add(unit)
                if (u, v) == (3, 10):
                    at19 = B["increases"](marks)
                    at40 = B["increases"]([b - start[0] for b in raw[1]])
                    for i in range(5, n - 5, 6):
                        assert at19[at40[i]] == i + 4
                        assert at19[at40[i + 3]] == i + 6
                        assert (
                            price[i + 3] - price[i - 1],
                            price[i + 5] - price[i + 2],
                        ) == (1111, 1012)
                        counts[amount] += 1
    assert counts == {3120: 310, 1820: 180}
    print("10 slot prices in twentieths", dict(groups), "return pairs", counts)


def check():
    contrast()
    cycles()
    panels()
    cap = Q(132 * 185, 184)
    x = cap - 113
    y = (113 - 4 * x) / 3
    assert Q(529, 4) * Q(184, 185) == Q(24334, 185)
    assert (3 * y + x) / (2 * x + y) == Q(7431, 7012) > Q(10597, 10000)
    assert x > 0 and y > 0


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
