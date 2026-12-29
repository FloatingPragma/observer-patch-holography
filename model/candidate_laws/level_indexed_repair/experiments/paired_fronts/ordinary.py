"""Transfer the route counts to the ordinary full-stock opening at 158."""

from collections import Counter, defaultdict
import gzip
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
FRONT = HERE.parent / "particle_identification/propagation/ordinary_front"


def counts(data):
    source = data["source"]
    assert source == 158
    chart = {int(k): row for k, row in data["charts"].items()}
    distance = {source: 0}
    for d in range(14):
        for u in [x for x in distance if distance[x] == d]:
            for v in chart[u][0]:
                if v is not None:
                    distance.setdefault(v, d+1)

    issues, receipts = defaultdict(list), defaultdict(list)
    window = {source: (0, 0)}
    for u in distance:
        doors, slots = chart[u]
        raw = bytes.fromhex(data["marked"][str(u)])
        assert bytes(w & ~8 for w in raw) == bytes.fromhex(data["erased"][str(u)])
        for j, w in enumerate(raw, 1):
            side = w % 8
            if side < 3:
                issues[u, doors[side]].append((j, w >> 3))
            else:
                receipts[slots[side-3], u].append((j, w >> 3))
        if u != source:
            first = next(i for i, w in enumerate(raw, 1) if w % 8 >= 3 and w & 8)
            end = next(i for i, w in enumerate(raw, 1) if i > first and w % 8 < 3)
            window[u] = first, end

    available, delivered = {source: 1}, {source: 1}
    missing = []
    for u, d in distance.items():  # insertion order is breadth first
        if u == source:
            continue
        first, end = window[u]
        available[u] = delivered[u] = 0
        for v in chart[u][1]:
            if distance.get(v) != d-1:
                continue
            available[u] += available[v]
            marked = []
            for (s, mask), (r, other) in zip(issues[v, u], receipts[v, u], strict=True):
                assert mask == other
                if mask & 1 and s >= window[v][1]:
                    marked.append(r)
            if any(first <= r < end for r in marked):
                delivered[u] += delivered[v]
            else:
                missing.append((u, v, first, end, min(marked, default=None)))
    return distance, available, delivered, missing


def timing(data, depth, hits, u):
    slots = data["charts"][str(u)][1]
    pilot = min(v for v in slots if v is not None and depth[v] == 9)
    raw = bytes.fromhex(data["marked"][str(u)])
    end = next(i for i, w in enumerate(raw, 1) if w % 8 >= 3 and w & 8)
    received = [w for w in raw[:end] if w % 8 >= 3]
    assert depth[u] == 8 and end == 23 and len(received) == 11
    before = sum(slots[w % 8-3] == pilot for w in received[:-1])
    return raw[:end], bytes(received), slots.index(pilot), before, hits[u], pilot


def check():
    with gzip.open(FRONT / "books.json.gz") as f:
        data = json.load(f)
    depth, routes, hits, missed = counts(data)
    a, b, c, d = (timing(data, depth, hits, u) for u in (238, 212, 1614, 1662))
    assert a[:4] == b[:4] and a[2:] == (0, 4, 6, 233) and b[4:] == (4, 215)
    assert c[1:4] == d[1:4] and c[2:] == (2, 3, 6, 1611) and d[4:] == (1, 1657)
    totals = []
    for n in range(1, 7):
        row = [u for u in depth if depth[u] == 2*n]
        assert all(routes[u] == hits[u] for u in row)
        assert Counter(hits[u] for u in row) == Counter(
            comb(n, k) for k in range(n) for _ in range(6))
        totals.append(sum(hits[u] for u in row))
    assert missed == [(888, 867, 40, 43, 47)]
    assert (routes[888], hits[888]) == (7, 6)
    outer = [u for u in depth if depth[u] == 14]
    return totals, (len(outer), sum(routes[u] for u in outer), sum(hits[u] for u in outer))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
