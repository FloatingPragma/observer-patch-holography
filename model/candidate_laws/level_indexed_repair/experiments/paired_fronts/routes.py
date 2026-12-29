"""Price the first arrivals at independently addressed detectors."""

from collections import Counter, defaultdict, deque
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
M = runpy.run_path(str(HERE / "moving.py"))


def roster(data):
    """Use one paired payment in each direction to certify the working contacts."""
    near, order, words = {}, {}, {}
    for key, (doors, incoming, raw) in data["books"].items():
        u = int(key)
        near[u], order[u] = doors, incoming
        first = {}
        for byte in bytes.fromhex(raw):
            first.setdefault(byte % 8, byte >> 3)
        assert set(range(3)) <= first.keys()
        words[u] = first
    for u, row in near.items():
        for i, v in enumerate(row):
            if v in near:
                assert u in near[v] and words[u][i] == words[v][3+order[v].index(u)]
    return near, order


def pathways(near, start, stops):
    """All shortest paths, including any alternatives outside the measured hexagon."""
    todo = deque([start])
    length = {start: 0}
    previous = defaultdict(list)
    while todo:
        u = todo.popleft()
        for v in near[u]:
            if v not in near:
                continue
            if v not in length:
                length[v] = length[u]+1
                todo.append(v)
            if length[v] == length[u]+1:
                previous[v].append(u)

    def back(v):
        if v == start:
            yield [start]
        for u in previous[v]:
            for path in back(u):
                yield path+[v]

    return [sorted(back(v)) for v in stops]


def setup(key):
    data = M["load"](key)
    (points, _), _ = M["fronts"](data)
    homes = {p: u for u, p in points.items()}
    near, order = roster(data)
    readings = []
    for sign in (1, -1):
        stops = [homes[4*sign, -sign*k] for k in range(5)]
        for source in (homes[0, 0], homes[-4*sign, 2*sign]):
            readings.append((source, stops, pathways(near, source, stops)))
    return near, order, readings


def unpack(near, order, source, paid):
    path = [source]
    first = {}
    uses = Counter()
    for i, (side, incoming) in enumerate(paid):
        u = path[-1]
        assert side in range(3)
        first.setdefault(u, side)
        assert side == (first[u]+uses[u]) % 3
        uses[u] += 1
        v = near[u][side]
        if v not in near:
            assert incoming is None and i+1 == len(paid)
        else:
            assert incoming in range(3, 6) and order[v][incoming-3] == u
        path.append(v)
    return path, first


def square(row):
    coefficients = Counter()
    for (i, a), (j, b) in product(enumerate(row), repeat=2):
        coefficients[i+j] += a*b
    return [coefficients[i] for i in range(2, 7)]


def check(key):
    near, order, menu = setup(key)
    with gzip.open(HERE / f"routes-{key}.json.gz") as f:
        data = json.load(f)
    stats = Counter()
    for j, (row, (source, stops, groups)) in enumerate(zip(data, menu, strict=True)):
        start, outlets, measured, controls = row
        assert (start, outlets) == (source, stops)
        n = 8 if j % 2 == 0 else 16
        expected = [1, 4, 6, 4, 1] if n == 8 else square(observed)
        seen = Counter()
        required = {tuple(p) for paths in groups for p in paths}
        missed = set(near[source])-{p[1] for p in required}
        for paid, totals, signature in measured:
            assert len(bytes.fromhex(signature)) == 32
            assert len(paid) == n
            path, first = unpack(near, order, start, paid)
            assert len(first) == n and path[-1] not in first
            required.remove(tuple(path))
            assert totals[stops.index(path[-1])] >= 1
            seen[path[-1]] += 1
        assert not required
        observed = [seen[u] for u in stops]
        assert observed == expected
        stats[n] += sum(observed)
        for paid, totals, signature in controls:
            assert len(bytes.fromhex(signature)) == 32
            path, _ = unpack(near, order, start, paid)
            missed.remove(path[1])
            assert len(paid) == n or path[-1] not in near
            assert not set(stops).intersection(path)
            stats["controls"] += 1
            stats["late"] += sum(totals)
        assert not missed
    return stats


def shells(key):
    near, order, menu = setup(key)
    with gzip.open(HERE / f"shells-{key}.json.gz") as f:
        data = json.load(f)
    source = data["source"]
    assert source == menu[0][0] and len(bytes.fromhex(data["settlements"])) == 32
    depth = {source: 0}
    for d in range(8):
        for u in [v for v in depth if depth[v] == d]:
            for v in near[u]:
                if v in near:
                    depth.setdefault(v, d+1)
    hits, correlated = Counter(), Counter()
    for digits, paid in zip(product(range(3), repeat=8), data["tickets"], strict=True):
        path, first = unpack(near, order, source, paid)
        assert len(paid) == 8 or path[-1] not in near
        assert all(side == digits[depth[u]] for u, side in first.items())
        if len(paid) == 8:
            hits[path[-1]] += 1
            if len(set(digits)) == 1:
                correlated[path[-1]] += 1
    result = []
    for _, stops, _ in menu[::2]:
        assert [hits[u] for u in stops] == [1, 4, 6, 4, 1]
        result.append(tuple(correlated[u] for u in stops))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "202"):
        print(case, check(case), shells(case))
