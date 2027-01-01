"""Range tests on three arms and on two diagonals, with arbitrary positive local tick lengths."""

from bisect import bisect_right
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from itertools import combinations
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
OLD = HERE.parents[1] / "interval_clock"


def arms(graph, origin, r=4):
    adj = R["neighbourhood"](graph)
    panel = R["rings"](adj, origin, r)
    options = sorted(u for u, d in panel.items() if d == r)
    blocked = {u: R["rings"](adj, u, 2*r-1) for u in options}
    return next((triple for triple in combinations(options, 3)
                 if all(v not in blocked[u] for u, v in combinations(triple, 2))), None)


def insets(graph, root, group):
    for u in group:
        paths = R["R"]["MOUNT"]["routes"](graph, u, 16)
        for v in (root, *group):
            if v != u:
                yield u, v, paths[v][-2]


DIGESTS = {
    "whole": "33893b5793fa4447061672e6c1739dd00f2e95c4bdc6425e0296f881001b2e65",
    "patch": "129834188e3cf5e6226d483fb876d030ff70a60aa9e41e999f9f1f82a39b3cda",
    "thin": "f34534dcd5128c71483278e31d0b909b93fbf2427e3e81a7c78353ab6ee170bc",
}


def load(key):
    raw = gzip.decompress((HERE / ("range-"+key+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[key]
    return json.loads(raw)


def comparisons(graph, root, group, r):
    for u in group:
        for v in (root, *group):
            if v == u:
                continue
            if v == root:
                for k in range(2, 4*r, 2):
                    yield u, v, k, r
            else:
                for k in range(1, 2*r, 2):
                    yield u, v, k, 2*r
        if r >= 5:
            routes = R["R"]["MOUNT"]["routes"](graph, u, 2*r)
            neighbour = routes[root][2]
            yield u, root, 1, r
            for k in range(2, 2*r, 2):
                yield u, neighbour, k, 1


def check_order(book, tests):
    """Propagate only the queried event bits via local order and matched tickets."""
    ids = {}
    for u, v, k, d in tests:
        for event in [(v, k+d), *((u, i) for i in (k, k+1, k+2*d-1, k+2*d))]:
            if event not in ids:
                ids[event] = 1 << len(ids)

    @lru_cache(None)
    def past(u, credit):
        if not credit:
            return 0
        pos = book.position(u, credit)
        v, issue = book.sender(u, pos)
        sent = bisect_right(book.receipts[v], issue)
        union = past(u, credit-1) | past(v, sent)
        return union | ids.get((u, credit//3), 0) if not credit % 3 else union

    hits = Counter()
    for u, v, k, d in tests:
        hits["asked"] += 1
        try:
            there = past(v, 3*(k+d))
            early = past(u, 3*(k+2*d-1))
            late = past(u, 3*(k+2*d))
        except AssertionError as error:
            if error.args and error.args[0][0] == "Missing prefix":
                hits["missing"] += 1
                continue
            raise
        event = ids[v, k+d]
        ok = (there & ids[u, k] and not there & ids[u, k+1]
              and not early & event and late & event)
        hits["matched" if ok else "missed"] += 1
    return hits


def verify(data, r):
    root = data.get("centre") or data["mounting"]["origin"]
    book = R["R"]["Books"](data)
    group = arms(book.graph, root, r)
    if not group:
        return None, {}
    tests = list(comparisons(book.graph, root, group, r))
    counts = check_order(book, tests)
    if r == 4 and "reports" in data:
        pairs = list(insets(book.graph, root, group))
        assert [tuple(row[:3]) for row in data["reports"]] == pairs
        peer = {(u, v): (a, b) for u, v, w, a, b in data["reports"]}
        for u, v, k, d in tests:
            counts["inset"] += R["bracket"](peer[u,v], k, k+d) == (0, 2*d-1)
    return group, counts


def diagonals(adj, root, distance):
    """Select from contacts alone, before reading any book."""
    ring = R["rings"](adj, root, 6)
    outer = sorted(u for u, d in ring.items() if d == 6)
    inner = sorted(u for u, d in ring.items() if d == 3)
    for a, c in combinations(outer, 2):
        if distance(a).get(c) != 12:
            continue
        mid = [u for u in inner if distance(a).get(u) == distance(c).get(u) == 6]
        for b, d in combinations(mid, 2):
            if distance(b).get(d) == 6:
                return a, b, c, d


def quad_comparisons(graph, root, quad):
    for i, u in enumerate(quad):
        for v in (quad[i-1], quad[(i+1) % 4]):
            for k in (1, *range(2, 24, 2)):
                yield u, v, k, 6
        for k in range(1, 12, 2):
            yield u, quad[(i+2) % 4], k, (12 if i % 2 == 0 else 6)
        neighbour = R["R"]["MOUNT"]["routes"](graph, u, 12)[root][2]
        for k in range(2, 12, 2):
            yield u, neighbour, k, 1


def verify_quad(data):
    origin = data["centre"]
    book = R["R"]["Books"](data)
    adj = R["neighbourhood"](book.graph)

    @lru_cache(None)
    def distance(u):
        return R["rings"](adj, u, 12)

    ring = R["rings"](adj, origin, 6)
    for root in sorted(ring, key=lambda u: (ring[u], u)):
        quad = diagonals(adj, root, distance)
        if quad:
            rows = list(quad_comparisons(book.graph, root, quad))
            return root, quad, check_order(book, rows)
    return None, None, {}


def countermodel(data):
    """Three arms with fixed costs and three nearby witnesses, in a plane."""
    root = data["centre"]
    book = R["R"]["Books"](data)
    group = arms(book.graph, root, 4)
    witnesses = [R["R"]["MOUNT"]["routes"](book.graph, u, 12)[root][2] for u in group]
    stations = [root, *group, *witnesses]
    rows = []
    for i, u in enumerate(stations):
        for j, v in enumerate(stations):
            if i == j:
                continue
            if min(i, j) == 0:
                d = 4 if max(i, j) <= 3 else 3
            elif abs(i-j) == 3:
                d = 1
            else:
                d = 8 - int(i > 3) - int(j > 3)
            for k in range(1, 37-2*d):
                rows.append((u, v, k, d))
    return check_order(book, rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    old = run_path(str(OLD / "books.py"))
    for name in ("4", "202", "3", "reverse", "thin", "2"):
        print("archive", name, verify(old["load"](name), 4), flush=True)
    for name in DIGESTS:
        data = load(name)
        for radius in (4, 5, 6):
            print(name, radius, verify(data, radius), flush=True)
        print(name, "countermodel", countermodel(data), flush=True)
        root, quad, counts = verify_quad(data)
        print(name, "diagonals", root, quad, counts, flush=True)
        if root is not None and root != data["centre"]:
            print(name, "new centre", verify(dict(data, centre=root), 6), flush=True)
