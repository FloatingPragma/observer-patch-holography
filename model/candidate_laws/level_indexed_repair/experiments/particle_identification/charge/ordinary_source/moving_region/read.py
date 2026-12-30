"""Measure the stock plus paid-door excess in balls about each working receipt."""

from collections import Counter, deque
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

# The optional argument lets this reader run before installation under ordinary_source.
SOURCE = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) == 2
    else Path(__file__).resolve().parents[1]
)
LOCAL = run_path(str(SOURCE / "read.py"))
FAR = run_path(str(SOURCE / "far_flight.py"))
MODES = (
    (1, 0),
    (1, 1),
    (1, 2),
    (0, 1),
)  # Reversing any scalar leaves its equality tests unchanged.


def load(path):
    with gzip.open(path, "rt") as archive:
        return json.load(archive)


def distances(graph, centre):
    result = [-1] * len(graph)
    result[centre] = 0
    queue = deque([centre])
    while queue:
        u = queue.popleft()
        step = result[u] + 1
        for v in graph[u]:
            if result[v] == -1:
                result[v] = step
                queue.append(v)
    return result


def boundary(path, position, distances_at_receipt, radius, vector):
    """Read the fixed ball's incoming and outgoing boundary payments up to this receipt."""

    def inside(u):
        return distances_at_receipt[u] <= radius

    a, b = vector[path[0]] if inside(path[0]) else (0, 0)
    for u, v in zip(path[:position], path[1 : position + 1], strict=True):
        sign = int(inside(v)) - int(inside(u))
        x, y = vector[v]
        a += sign * x
        b += sign * y
    return a % 3, b % 3


def survey(name, path, graph, vector, dates=None):
    sites = sorted(set(path))
    index = {u: i for i, u in enumerate(sites)}
    rows = {}
    for u in sites:
        full = distances(graph, u)
        row = [full[v] for v in sites]
        assert min(row) >= 0
        rows[u] = bytes(row)  # Every distance here is checked to fit an unsigned byte.
    diameter = max(max(row) for row in rows.values())
    choices = range(diameter + 1)
    vector_ok = set(choices)
    scalar_ok = [set(choices) for _ in MODES]
    grant = vector[path[0]]
    turns = {}
    misses = []
    samples = {
        ("original", 2): (0, 1, 2),
        ("original", 284): (41, 47, 48),
        ("16734", 3787): (191, 192),
        ("16734", 3814): (0, 1, 2, 3, 4),
    }
    for step, u in enumerate(path):
        x, y = vector[u]
        if step:
            sender = path[step - 1]
            i = index[sender]
            a, b = turns.get(i, (0, 0))
            sx, sy = vector[sender]
            delta = ((a + sx - x) % 3, (b + sy - y) % 3)
            if delta == (0, 0):
                turns.pop(i, None)
            else:
                turns[i] = delta
        shells_x = [0] * (diameter + 1)
        shells_y = shells_x.copy()
        row = rows[u]
        for i, (a, b) in turns.items():
            r = row[i]
            shells_x[r] += a
            shells_y[r] += b
        readings = []
        for r in choices:
            x = (x + shells_x[r]) % 3
            y = (y + shells_y[r]) % 3
            readings.append((x, y))
            dx, dy = x - grant[0], y - grant[1]
            if dx or dy:
                vector_ok.discard(r)
                for m, (mx, my) in enumerate(MODES):
                    if (mx * dx + my * dy) % 3:
                        scalar_ok[m].discard(r)
        assert readings[-1] == grant
        if dates is not None and step and readings[min(48, diameter)] != grant:
            misses.append((step, path[step - 1], u, dates[step - 1], readings[48]))
        if (name, step) in samples:
            full = distances(graph, u)
            radii = samples[name, step]
            assert all(
                boundary(path, step, full, r, vector) == readings[r] for r in radii
            )
            print(
                name,
                "arrival",
                step,
                "register",
                u,
                "regional sums",
                [(r, readings[r]) for r in radii],
            )
        if (name, step) == ("original", 2):
            assert path[:3] == [0, 4097, 8192] and readings[:3] == [
                (0, 0),
                (0, 2),
                (1, 0),
            ]
        if (name, step) in (("original", 284), ("16734", 3787)):
            target, r, excess, holder, held = {
                "original": (1574, 47, (2, 1), 2048, (2, 2)),
                "16734": (37381, 191, (2, 2), 2051, (2, 1)),
            }[name]
            outside = {sites[i]: value for i, value in turns.items() if row[i] > r}
            assert u == target and readings[r] == excess and outside == {holder: held}
        if (name, step) == ("16734", 3814):
            assert u == 39936 and readings[:5] == [(0, 0)] * 3 + [(1, 0), (2, 2)]
    if dates is not None:
        print("Frozen radius 48 mismatches, first ticket:", len(misses), misses[:1])
        assert not misses and diameter <= 48
    active = [
        min(valid)
        for valid, (a, b) in zip(scalar_ok, MODES, strict=True)
        if (a * grant[0] + b * grant[1]) % 3
    ]
    print(
        name,
        "working receipts",
        len(path) - 1,
        "source",
        grant,
        "minimum vector radius",
        min(vector_ok),
        "eligible scalar minima",
        active,
    )
    return min(vector_ok), min(active, default=None)


def witnesses(arms, flights, graph, vector):
    names = ("original", "opposite", "zero", "same")
    prefixes = []
    odd_readings = []
    d = distances(graph, 1574)
    for name in names:
        route, dates = flights[name][:2]
        k = next(
            i
            for i, u in enumerate(route)
            if i and u == 1574 and dates[i - 1][1] == 2320
        )
        counts = Counter(route[:k]) + Counter(route[1 : k + 1])
        pages = arms[name]["books"]
        prefix = {
            u: (u == route[0], bytes.fromhex(pages[str(u)][3])[:n])
            for u, n in counts.items()
        }
        prefixes.append(prefix)
        assert dates[k - 1] == (2322, 2320)
        # Independently read 4097's own paid doors, with its two grounded payee weights.
        odd = 0
        for raw in prefix.get(4097, (False, b""))[1]:
            slot = raw % 8
            if slot < 3:
                target = LOCAL["contacts"](4097)[slot]
                odd += vector[4097][1] - vector[target][1]
        odd_readings.append(-odd % 3)
    assert odd_readings == [1, 2, 0, 0] and d[4097] == 45
    for a, b in combinations(prefixes[:3], 2):
        differences = [d[u] for u in a.keys() | b.keys() if a.get(u) != b.get(u)]
        assert min(differences) == 42
    print(
        "Receipt 2320 at 1574. First compact-book or admission difference at radius 42 in all three sign pairs. 4097:",
        odd_readings,
    )


def main():
    archive = load(SOURCE / "books.json.gz")
    serial = load(FAR["ORDINARY"] / "flights.json.gz")
    assert archive["blank"] == 0 and archive["opening_issues"] == 83561081
    peers = FAR["LAB"]["levels"]()
    graph = [
        tuple(v for v in peers.get(u, ()) if v in peers) for u in range(LOCAL["SINK"])
    ]
    q = LOCAL["METER"]["weights"]()
    vector = {u: LOCAL["vector"](q, u) for u in peers}
    flights = {key: LOCAL["flight"](arm, q) for key, arm in archive["arms"].items()}
    paths = {key: rec[0][:-1] for key, rec in flights.items()}
    for key, books in serial["witnesses"].items():
        route = FAR["LAB"]["trace"](books, peers)
        if key == "1":
            assert route == paths["original"]
        else:
            paths[key] = route
    expected = {
        "original": (48, 47),
        "same": (39, 39),
        "opposite": (48, 47),
        "zero": (42, None),
        "mirror": (27, 26),
        "42": (119, 118),
        "16734": (192, 192),
        "298355": (129, 129),
    }
    assert paths.keys() == expected.keys()
    witnesses(archive["arms"], flights, graph, vector)
    for key, path in paths.items():
        assert survey(key, path, graph, vector) == expected[key]
    holdout = load(Path(__file__).with_name("second.json.gz"))
    second, dates = LOCAL["flight"](holdout, q)[:2]
    assert second[0] == 0 and len(second) - 2 == 261
    lengths = FAR["LAB"]["unpack"](serial, "length", "<i")
    assert lengths[1] == len(second) - 2
    first = archive["arms"]["original"]["books"]
    for u in first.keys() & holdout["books"].keys():
        hand, issued, credit, raw = first[u]
        old = bytes.fromhex(raw)
        turns = sum(c % 8 < 3 for c in old)
        assert holdout["books"][u][:3] == [
            (hand + turns) % 3,
            issued + turns,
            credit + len(old) - turns,
        ]
    assert survey("2", second[:-1], graph, vector, dates) == (27, 26)
    assert serial["dates_at_cut"]["16734"]["39936"] + 1 == 2417
    for symbol, expected in (("0", 0x3C), ("8", 0x7C), ("16", 0xBC)):
        marked = serial["symbols"]["16734"][symbol]
        assert FAR["LAB"]["trace"](marked, peers) == paths["16734"]
        assert bytes.fromhex(marked["39936"])[0] == expected
    print(
        "Same 39936 receipt 2417, three payload bytes 3c/7c/bc, unchanged working route"
    )


if __name__ == "__main__":
    assert __debug__ and len(sys.argv) <= 2
    main()
