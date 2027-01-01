"""Reconstruct the static chart from positive row links and negative seven-step tests."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
T = runpy.run_path(str(HERE / "triangle.py"))
PIN = "4e6d4e8239832fb9505ad7ef2ca1a45b790139e02f26cd9445742e2a5a18d034"
LAST = 14


def source(key):
    if key != "4":
        return T["panel"](key)
    raw = (HERE / "ring-4.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(gzip.decompress(raw))
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["origin"] == 612 and data["beacons"] == [76, 948, 1572]
    assert data["options"] == dict(level=4, placement=1, seed=60919, stock=4,
                                  reverse_priority=False)
    return data


def close(raw, bit):
    """The first group with a receipt carrying this one label."""
    credit = 0
    for byte in bytes.fromhex(raw):
        if byte % 8 >= 3:
            credit += 1
            if (byte >> 3) & bit:
                return (credit+2)//3
    return None


def height(p):
    x, y = p
    return max(abs(x), abs(y), abs(x+y))


def labels(data):
    """The third beacon and every path decision remain outside this reader."""
    pairs = {u: tuple(close(data["books"][str(u)][2], bit) for bit in (1, 2))
             for u in data["panel"]}
    if any(None in t for t in pairs.values()):
        return None
    a, b = pairs[data["origin"]]
    points = {u: (i-a, j-b) for u, (i, j) in pairs.items()}
    if len(points) != 61 or len(set(points.values())) != 61 or max(map(height, points.values())) > 4:
        return None
    return points


def squared(p, q):
    x, y = p[0]-q[0], p[1]-q[1]
    return x*x+x*y+y*y


def margin(p):
    """Distance to the nearer end of the enrolled horizontal row."""
    x, y = p
    return min(x-max(-4, -4-y), min(4, 4-y)-x)


def network(points):
    sq = {(u, v): squared(p, q) for u, p in points.items() for v, q in points.items()}
    links = {u: [v for v, q in points.items() if sq[u, v] == 1 and
                 (p[1] == q[1] or height(p) == height(q) == 4)] for u, p in points.items()}
    across = [(u, v) for (u, v), s in sq.items() if s == 48]
    assert {u for u, _ in across} == {u for u, p in points.items() if height(p) == 4}
    distances = {}
    for u in points:
        todo = [u]
        d = {u: 0}
        for v in todo:
            for w in links[v]:
                if w not in d:
                    d[w] = d[v]+1
                    todo.append(w)
        assert len(d) == 61
        distances[u] = d
    return sq, links, across, distances


def implied_absence(i, j, prior):
    """Can a path here complete one forbidden seven-step connection?"""
    return any(max(0, j+tail-7) <= min(i-head, LAST-7) for head, tail in prior)


def compare(points, link):
    sq, links, across, d = network(points)
    for u, vs in links.items():
        for v in vs:
            assert all(link(u, i, v, i+1) for i in range(LAST))
    for u, v in across:
        assert all(not link(u, i, v, i+7) for i in range(LAST-6))

    stats = Counter()
    for (u, v), s in sq.items():
        if u == v:
            continue
        left, right = margin(points[u]), margin(points[v])
        gap = height((points[u][0]-points[v][0], points[u][1]-points[v][1]))
        prior = [(d[a][u], d[v][b]) for a, b in across]
        for i in range(LAST+1):
            for j in range(i, LAST+1):
                k = j-i
                actual = link(u, i, v, j)
                stats["hex_errors"] += actual != (k >= gap)
                # The full chart with all dates equal to their local indices.
                stats["violations"] += (k*k < s if actual else 48*k*k > 49*s)
                if (k == 1 and v in links[u]) or (k == 7 and s == 48):
                    stats["calibration"] += 1
                    continue
                if min(i, LAST-i) < left or min(j, LAST-j) < right:
                    stats["outside"] += 1
                    continue
                if k*k < s:
                    expected = False
                    forced = implied_absence(i, j, prior)
                elif 48*k*k > 49*s:
                    expected = True
                    forced = d[u][v] <= k
                else:
                    stats["band"] += 1
                    continue
                stats["implied" if forced else ("paths" if expected else "absences")] += 1
                if expected != actual:
                    stats["wrong"] += 1
    return dict(stats)


def check(key):
    data = source(key)
    points = labels(data)
    if points is None:
        return None
    paths = T["M"]["P"]["Paths"](data, LAST)
    try:
        # Only the origins that reached each close count. No service timestamps.
        def link(u, i, v, j):
            pos = paths.receipts[v][3*j-1] if j else 0
            return bool(paths.after(v, pos) & (paths.index[u] << (i*len(paths.origins))))

        result = compare(points, link)
    finally:
        paths.after.cache_clear()
    result["enrolled_dates"] = sum(LAST+1-2*margin(p) for p in points.values())
    result["third"] = sum(close(data["books"][str(u)][2], 4) == 8-x-y
                          for u, (x, y) in points.items())
    return result


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    for case in ("4", "3", "reverse", "202", "thin"):
        print(case, check(case))
