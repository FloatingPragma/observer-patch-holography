"""Read the two-component clock directly from the registered payments."""

from collections import Counter, defaultdict
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
P = runpy.run_path(str(HERE / "paths.py"))
R = P["R"]
SPAN = 8


def load(key):
    with gzip.open(HERE / f"moving-{key}.json.gz") as f:
        data = json.load(f)
    assert data["law"] == "level_indexed_repair/0.1"
    level, centre = (202, 1338) if key == "202" else (3, 2302)
    assert data["options"] == dict(level=level, seed=1843, placement=1,
                                   reverse_priority=key == "reverse",
                                   stock=2 if key == "thin" else 4)
    assert data["origin"] == centre
    assert len(set(data["panel"]+data["beacons"])) == 64
    return data


def fronts(data):
    panel = data["panel"]
    assert len(panel) == 61
    dates = {u: R["dates"](data["books"][str(u)][2]) for u in panel}
    if not all({1, 2, 4} <= set(row) for row in dates.values()):
        return None, {"missing beacon": True}
    points = R["chart"](panel, data["origin"], dates)
    disk = {(x, y) for x, y in product(range(-4, 5), repeat=2)
            if R["local"]((x, y), (0, 0)) <= 4}
    stats = Counter()
    stats["addresses"] = len(set(points.values()))
    stats["third"] = sum(R["group"](dates[u], 4) == 8-x-y for u, (x, y) in points.items())
    readings = {}
    blocks = [panel[j:j+5] for j in range(0, len(panel), 5)]
    for (sources, _, words), roster in zip(data["exposures"], blocks, strict=True):
        assert sources == roster
        for u, raw in zip(panel, words, strict=True):
            measured = R["dates"](raw)
            for i, v in enumerate(sources):
                bit = 1 << i
                date = R["group"](measured, bit) if bit in measured else None
                readings[v, u] = date
                stats["fronts"] += date == R["local"](points[v], points[u])
    assert len(readings) == len(panel)**2
    if set(points.values()) != disk or stats["third"] != 61 or stats["fronts"] != 61**2:
        return None, stats
    return (points, readings), stats


def causal(data, readings):
    """Match both ends and compare every later close with the earlier light experiment."""
    paths = P["Paths"](data, SPAN)
    reach = set()
    for v in data["panel"]:
        for end in range(SPAN+1):
            pos = paths.receipts[v][3*end-1] if end else 0
            bits = paths.after(v, pos)
            for start in range(end+1):
                for u in data["panel"]:
                    flag = paths.index[u] << (start*len(paths.origins))
                    linked = bool(bits & flag)
                    assert linked == (readings[u, v] <= end-start)
                    if linked:
                        reach.add(((start, u), (end, v)))
    paths.after.cache_clear()
    return reach


def diamonds(points, reach, origin, S, W):
    """Take actual two-leg paths through one representative. Only then pool readings."""
    start = (0, origin)
    first, ends = defaultdict(list), {}
    for a, b in reach:
        if a != start:
            continue
        t, u = b
        x, y = points[u]
        first[t+x].append((b, t-x, x+2*y))
        if t+x == S and x+2*y == 0:
            ends[t-x] = b
    free, fixed = set(), set()
    for p, stop in ends.items():
        other = ends.get(2*W-p)
        if other is None:
            continue
        for s, arms in first.items():
            left = [(w, u) for a, w, u in arms if (a, stop) in reach]
            right = [(w, u) for a, w, u in arms if (a, other) in reach]
            for (w, u), (v, z) in product(left, right):
                assert (w+v) % 2 == 0
                report = s, (w+v)//2, u, z
                free.add(report)
                if p == W and w == v:
                    fixed.add(report)
    return free, fixed


def check(key):
    data = load(key)
    calibration, stats = fronts(data)
    if calibration is None:
        assert key == "thin"
        return stats, {}
    points, readings = calibration
    reach = causal(data, readings)
    counts = {}
    for S, W in ((4, 4), (8, 2), (8, 0)):
        reports = diamonds(points, reach, data["origin"], S, W)
        counts[S, W] = tuple(map(len, reports))
    return stats, counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "reverse", "thin", "202"):
        print(case, check(case))
