"""Identify the missing contacts using only consecutive runs in local books."""

from collections import Counter
import gzip
from itertools import combinations_with_replacement, groupby
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE / "read.py"))
M = runpy.run_path(str(HERE / "mount.py"))


def read(key):
    data = R["load"](key)
    with gzip.open(HERE / f"motion-{key}.json.gz") as f:
        run = json.load(f)
    for k in ("law", "options", "origin", "beacons"):
        assert data[k] == run[k]
    graph = {int(u): row[0] for u, row in data["books"].items()}
    distance = M["distances"](graph, data["origin"], 15)
    assert all(v in graph for u in distance for v in graph[u])
    assert run["near"] == sorted(u for u, d in distance.items() if d <= 9)
    assert run["sites"] == sorted(u for u, d in distance.items() if d in (0, 2))
    return run, data, distance


def blocks(data, roster, raw):
    """Stop at a change of direction, discarding the last unfinished block."""
    result = {}
    for u, word in zip(roster, raw, strict=True):
        near, order, _ = data["books"][str(u)]
        parts = [(incoming, list(chunk)) for incoming, chunk in
                 groupby(bytes.fromhex(word), key=lambda x: x % 8 >= 3)]
        assert len(parts) >= 8
        entries = result[u] = []
        for j, (incoming, group) in enumerate(parts[:-1]):
            assert incoming == ((u+j) % 2 == 1)
            assert all(x % 8 < 6 and x < 64 for x in group)
            partners = [(order[x % 8-3] if incoming else near[x % 8], x >> 3)
                        for x in group]
            entries.append(partners)
    return result


def compare(parts, graph, distance, t):
    """At a payer, and independently from the records of its three neighbours."""
    missing = Counter()
    witnesses = Counter()
    for u, row in parts.items():
        if u % 2 != t % 2 or distance[u] > 2+t:
            continue
        actual = dict(row[t])
        assert 1 <= len(actual) == len(row[t]) <= 3
        # The neighbours count paid contacts from u even when u is withheld.
        others = {}
        for v in graph[u]:
            received = [label for source, label in parts[v][t] if source == u]
            if received:
                label, = received
                others[v] = label
            sent_before = sum(peer == v for turn in row[u % 2:t:2] for peer, _ in turn)
            got_before = sum(peer == u for turn in parts[v][u % 2:t:2] for peer, _ in turn)
            assert sent_before == got_before
        assert others == actual
        if len(others) < 3:
            witnesses[u] = 3-len(others)
        if t:
            incoming = dict(row[t-1])
            assert 1 <= len(incoming) == len(row[t-1]) <= 3
            if len(incoming) < 3:
                missing[u] = 3-len(incoming)
    return missing, witnesses


def forecast(graph, parts, launch):
    """All inputs after the opening are first issues and the declared contacts."""
    doors = {u: graph[u].index(row[u % 2][0][0]) for u, row in parts.items()}
    path = [launch]
    for _ in range(6):
        result = Counter()
        for u, q in path[-1].items():
            for _ in range(q):
                doors[u] = (doors[u]-1) % 3
                result[graph[u][doors[u]]] += 1
        path.append(result)
    return path


def location_tests(points, path, stats):
    def pair(step):
        places = list(step.elements())
        if not all(u in points for u in places):
            return None
        a, b = sorted(points[u] for u in places)
        if a[0] == b[0]:
            return a, b
        return None

    last = pair(path[0])
    all_shared = last is not None
    stats["initial"] += all_shared
    changed = False
    for t in (2, 4, 6):
        step = path[t]
        inside = all(u in points for u in step)
        current = pair(step)
        stats["inside", t] += inside
        stats["paired", t] += current is not None
        all_shared &= current is not None
        stats["continuous", t] += all_shared
        if last and current:
            stats["compared"] += 1
            assert R["paired"](last, current) <= 1
            changed |= current[1][1]-current[0][1] != last[1][1]-last[0][1]
        last = current
    stats["changed"] += changed and all_shared


def check(key):
    run, data, distance = read(key)
    points = R["calibrate"](data)
    graph = {int(u): row[0] for u, row in data["books"].items()}
    paths = {}
    menu = [()]+[(t,) for t in run["sites"]]+list(combinations_with_replacement(run["sites"], 2))
    stats = Counter()
    settings = ((reserve, pair) for reserve in (False, True) for pair in menu)
    for trial, setting in zip(run["rows"], settings, strict=True):
        reserve, source, _, raw = trial
        assert (reserve, tuple(source)) == setting
        parts = blocks(data, run["near"], raw)
        readings = [compare(parts, graph, distance, t) for t in range(7)]
        launch = readings[0][1]
        future = forecast(graph, parts, launch)
        assert launch == Counter(source)
        if reserve:
            assert readings[1][0] == future[1] and not readings[1][1]
            assert all(not inside and not outside for inside, outside in readings[2:])
            stats["absorbed"] += bool(source)
            continue
        for t, (inside, outside) in enumerate(readings[1:], 1):
            assert inside == outside == future[t]
            stats["predicted"] += bool(source)
        paths[tuple(source)] = future
        if len(source) == 2:
            location_tests(points, future, stats)
            a, b = (paths[u,] for u in source)
            first = next((t for t in range(7) if a[t]+b[t] != future[t]), None)
            # A completed turn leaves the next visitor's door unchanged.
            visits_a, visits_b = Counter(), Counter()
            touch = None
            for t in range(6):
                u, = a[t]
                v, = b[t]
                if u == v or visits_b[u] % 3 or visits_a[v] % 3:
                    touch = t
                    break
                visits_a[u] += 1
                visits_b[v] += 1
            assert first == (None if touch is None else touch+1)
            if first is not None:
                stats["nonlinear"] += 1
                stats["simultaneous"] += a[touch] == b[touch]
        for u in data["panel"]:
            word = raw[run["near"].index(u)]
            marks = R["dates"](word)
            x, y = points[u]
            times = [4+x, 4+y, 4-x-y]
            for tag, delay in zip((1, 2, 4), times):
                stats["old"] += (tag in marks and R["group"](marks, tag) == delay)
                seen = next((j//2+1 for j, step in enumerate(parts[u]) if j % 2 and
                             any(label & tag for v, label in step)), None)
                stats["block"] += seen == delay
                stats["tests"] += 1
    return stats, paths


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "202"):
        print(case, check(case)[0])
