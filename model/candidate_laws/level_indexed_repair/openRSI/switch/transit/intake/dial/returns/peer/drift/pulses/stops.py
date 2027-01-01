"""Test the four paired stops, the shorter tests and the necessary zero prices."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

W = run_path(str(Path(__file__).resolve().parents[4] / "radar/within.py"))
D = W["D"]
FIVE = ((17, 21), (19, 23), (29, 34), (31, 36), (32, 37))
SHORT = ((17, 21), (25, 30), (26, 31))


def audit(w, r, pair):
    graph = D["N"]["R"]["H"]["graph"](w, r["sink"])
    assert len(set(w) - {131, 170}) == 317
    places = {}
    for u, peer in ((131, 170), (170, 135)):
        places[u] = [(u, i) for i, e in enumerate(w[u]) if e == (1, peer)]
    assert (len(places[131]), len(places[170])) == (32, 37)

    def pulse(u, stop):
        return places[u][stop[u == 170] - 1]

    def outside(start):
        """Retain the latest signed index of every reached outside book."""
        latest = {}
        seen = set()
        stack = [start]
        while stack:
            event = stack.pop()
            if event in seen:
                continue
            seen.add(event)
            u, i = event
            if u not in (131, 170):
                latest[u] = max(latest.get(u, -1), i)
            stack.extend(graph[event])
        return latest

    def tied(stop):
        return outside(pulse(131, stop)) == outside(pulse(170, stop))

    intervals = {}

    def measure(u, lo, hi):
        key = (u, lo, hi)
        if key in intervals:
            return intervals[key]
        start, end = (pulse(u, t) for t in (lo, hi))
        counts = Counter(w[u][start[1] + 1 : end[1] + 1])
        # Recompute the maximum path from this particular start. An earlier
        # position at the same observer cannot be reached from that start.
        depth = {start: 0}
        stack = [end]
        while stack:
            e = stack.pop()
            if e in depth:
                continue
            if e[0] == u and e[1] < start[1]:
                depth[e] = -1
                continue
            need = [p for p in graph[e] if p not in depth]
            if need:
                stack.extend([e, *need])
                continue
            depth[e] = max(
                (depth[p] + (p[0] != e[0]) for p in graph[e] if depth[p] >= 0),
                default=-1,
            )
        assert depth[end] >= 0
        receipts = sum(n for (inc, _), n in counts.items() if inc)
        result = (receipts, sum(counts.values()) - receipts, depth[end]), counts
        intervals[key] = result
        return result

    def read(u, stops):
        return [measure(u, lo, hi)[0] for lo, hi in zip(stops, stops[1:])]

    assert all(map(tied, FIVE))
    left, right = (read(u, FIVE) for u in (131, 170))
    h, k, last = [row[2] for row in left[1:]]
    assert left == [(7, 7, 10), (32, 32, h), (6, 6, k), (3, 3, last)]
    assert right == [(6, 6, 10), (29, 30, h), (6, 6, k), (3, 3, last)]
    assert k < 2 * last
    t = Fraction(10 * last - h, 2 * last - k)
    assert 5 < t <= 11
    assert h - t * k + (2 * t - 10) * last == 0
    for u in (131, 170):
        first, _, middle, final = [
            measure(u, lo, hi)[1] for lo, hi in zip(FIVE, FIVE[1:])
        ]
        assert middle == Counter({e: 2 * n for e, n in final.items()})
        extra = Counter([(0, 96), (1, 96)]) if u == 131 else Counter()
        assert first == middle + extra

    short = all(map(tied, SHORT))
    if short:
        assert read(131, SHORT) == [(27, 27, 48), (3, 3, 6)]
        assert read(170, SHORT) == [(24, 24, 48), (3, 3, 6)]
    if pair == (27, 46):
        # Full equality implies equality on the four designated books.
        a, b, _, _ = D["projection"](w, r)
        candidates = [
            (i, j) for i, x in enumerate(a, 1) for j, y in enumerate(b, 1) if x == y
        ]
        assert tuple(filter(tied, candidates)) == FIVE
        for stops in combinations(FIVE, 3):
            a, b = (read(u, stops) for u in (131, 170))
            assert [v[2] for v in a] == [v[2] for v in b]
            for (_, i, x), (_, j, y) in (a, b):
                assert i * y > j * x
        assert (k, last, measure(131, FIVE[2], FIVE[4])[0][2]) == (36, 30, 68)
    return short, t


def check():
    cases = {}
    for key, w, r, _ in D["panels"]("within"):
        pair = tuple(map(int, key.split("-")[1:]))
        cases[pair] = audit(w, r, pair)
    assert set(cases) == W["PAIRS"] and len(cases) == 18
    missing = {pair for pair, (short, _) in cases.items() if not short}
    assert missing == {(12, 25), (5, 12), (5, 27), (27, 46)}
    worst = max(12 * t - 36 for _, t in cases.values())
    assert worst == 96
    print("18 full tests, 14 shorter tests, 10 triples on 27 and 46.")
    print("Largest sum of absolute date coefficients", worst)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
