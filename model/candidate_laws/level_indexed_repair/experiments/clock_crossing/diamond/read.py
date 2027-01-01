"""Read the upper two layers of a ticket interval before opening the clock reports."""

from bisect import bisect_right
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "two_lines" / "read.py"))


def reader(book, centre, start):
    """Match all inbound payments. One bit per reachable close, shared over all stops."""
    owner = []

    @lru_cache(None)
    def visit(u, credit):
        if not credit:
            return 0
        if u == centre and credit == 3*start:
            mask = 0
        else:
            entered = book.position(u, credit)
            v, paid = book.sender(u, entered)
            before = bisect_right(book.receipts[v], paid)
            mask = visit(u, credit-1) | visit(v, before)
            if not mask or u % 2 or credit % 3:
                return mask
        mask |= 1 << len(owner)
        owner.append(u)
        return mask

    def census(u, stop):
        mask = visit(u, 3*stop)
        count = Counter()
        while mask:
            i = mask.bit_length()-1
            count[owner[i]] += 1
            mask ^= 1 << i
        return count
    return census


def neighbourhood(graph):
    return {u: {v for w in adj if w in graph for v in graph[w] if v != u and v in graph}
            for u, adj in graph.items() if not u % 2}


def rings(adj, u, limit):
    dist = {u: 0}
    wall = {u}
    for r in range(1, limit+1):
        wall = {v for w in wall for v in adj[w] if v not in dist}
        dist.update(dict.fromkeys(wall, r))
    return dist


def bearing(adj, distances, v):
    r = distances[v]
    back = rings(adj, v, r)
    count = sum(x in back and d+back[x] == r for x, d in distances.items())
    return sector(r, count)


def sector(r, peak):
    delta = (r+2)**2-4*peak
    if delta < 0:
        return None
    d = isqrt(delta)
    if d*d != delta or d > r:
        return None
    return (r+d)//2, (r-d)//2


def forecast(n, a, b):
    """24 times the predicted area integrated over the interval."""
    r = a+b
    s = max(0, n-r)
    return 2*(12*a*b*s + 12*r*s*s + s**3 + max(0,s-a)**3 + max(0,s-b)**3)


def triangles(adj, u):
    return {tuple(sorted((u, v, w)))
            for v, w in combinations(adj[u], 2) if w in adj[v]}


def measure(adj, counts):
    """Only matched close counts and two-hop contacts, no coordinates or radii."""
    gross = sum(m-1 for m in counts.values())
    fringe = set()
    for u, m in counts.items():
        if m == 2:
            fringe.update(triangles(adj, u))
    correction = 0
    for face in fringe:
        values = [counts[v] for v in face]
        if 0 in values and max(values) == 2:
            correction += 2 if 1 in values else 3
    return 24*gross-correction


def inverse(count):
    """Infer shape from just the two highest bins of the local multiplicities."""
    histogram = Counter(count.values())
    top = max(histogram, default=0)
    if top < 2:
        return None
    h = histogram[top-1]
    if h % 2:
        return None
    r = h//2
    pair = sector(r, histogram[top])
    return None if pair is None else (top-1+r, *pair)


def compare(key):
    """Separate the regular-chart formula from the actual contact graph."""
    data = R["load"](key)
    book = R["Books"](data)
    adj = neighbourhood(book.graph)
    centre = data["lines"][0][7]
    left = rings(adj, centre, 12)
    panel = rings(adj, centre, 6)
    # This construction uses the graph only for forecasting and for joining faces.
    back = {v: rings(adj, v, 12) for v in panel}
    stats = Counter()
    for i in (5, 6):
        census = reader(book, centre, i)
        for u, r in sorted(panel.items()):
            pair = bearing(adj, panel, u)
            right = back[u]
            widths = {v: q+right[v] for v, q in left.items() if v in right}
            for n in range(max(1, r), 13):
                stats["asked"] += 1
                count = census(u, i+n)
                model = Counter({v: n+1-w for v, w in widths.items() if w <= n})
                value = measure(adj, count)
                stats["graph_counts"] += model == count
                stats["graph_sum"] += value == measure(adj, model)
                stats["no_path"] += not count
                stats["no_sector"] += pair is None
                if pair is None or not count:
                    continue
                expected = forecast(n, *pair)
                stats["tested"] += 1
                stats["exact"] += value == expected
                stats["positive"] += value == expected and value > 0
                stats["raw"] += 24*(sum(count.values())-len(count)) == expected
                guess = inverse(count)
                if guess is not None:
                    stats["inferred"] += 1
                    stats["identified"] += guess == (n, *pair)
    return stats


DIGESTS = {
    "whole": "1356684fab3160d31ccd4ac8fbf017d120c81e222590a938fa08a7eb1f3929cb",
    "patch": "b4d020cb439dfd0b0e78ff27fa9f5d754033a99022ae350f9a630fbc81331206",
    "thin": "454e593fc59da3f929ecdc2291fb53b9517c20f56586084491a546aba620e44a",
}


def load(key):
    raw = gzip.decompress((HERE / (key+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[key]
    data = json.loads(raw)
    level, centre, reverse, stock = R["MOUNT"]["CASES"][key]
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["centre"] == centre
    assert data["options"] == dict(level=level, seed=78193, placement=1, stock=stock,
                                   reverse_priority=reverse)
    return data


def bracket(peer, i, j):
    local, remote = peer
    last = remote[3*j-1]//3
    back = next((k for k, seen in enumerate(local[2::3], 1) if seen >= 3*j), None)
    if not last or back is None:
        return None
    return last-i, back-i


def enrol(graph, centre):
    adj = neighbourhood(graph)
    dist = rings(adj, centre, 6)
    anchors = {}
    for u in sorted(set(dist)-{centre}):
        pair = bearing(adj, dist, u)
        if pair is not None:
            anchors.setdefault(pair, u)
    routes = R["MOUNT"]["routes"](graph, centre, 13)
    for (x, y), u in sorted(anchors.items()):
        neighbours = [min(v for v in graph[u] if v in routes and len(routes[v]) == 2*(x+y)+j)
                      for j in (0, 2)]
        yield [u, x, y, *neighbours]


def central_event(book, centre, u, i, j):
    last = book.stamp(centre, u, 3*j)//3
    book.read(centre)
    back = next(k for k in range(1, len(book.receipts[centre])//3+1)
                if book.stamp(u, centre, 3*k) >= 3*j)
    return last-i, back-i


def monitors(key):
    data = load(key)
    centre = data["centre"]
    book = R["Books"](data)
    adj = neighbourhood(book.graph)
    stats = Counter()
    assert data["reports"] == list(enrol(book.graph, centre))
    for i in (5, 6):
        census = reader(book, centre, i)
        for u, x, y, near, far in data["reports"]:
            for n in range(x+y+1, 13):
                stats["asked"] += 1
                count = census(u, i+n)
                guess = inverse(count)
                if guess is None:
                    stats["no_path" if not count else "refused"] += 1
                    continue
                ticks, a, b = guess
                s = ticks-a-b
                back = ticks+a+b
                volume = measure(adj, count)
                first = bracket(data["monitors"][str(near)], i, i+n)
                second = bracket(data["monitors"][str(far)], i, i+n+1)
                direct = central_event(book, centre, u, i, i+n)
                stats["direct"] += direct == (s, back)
                stats["all"] += direct == (s, back) and first == (s, back-1) and second == (s, back+1)
                stats["answered"] += 1
                stats["shape"] += guess == (n, x, y)
                stats["volume"] += volume == forecast(*guess)
                stats["near"] += first == (s, back-1)
                stats["far"] += second == (s, back+1)
                stats["both"] += first == (s, back-1) and second == (s, back+1)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for case in R["DIGESTS"]:
        print(case, dict(compare(case)), flush=True)
    for case in DIGESTS:
        print(case, dict(monitors(case)), flush=True)
