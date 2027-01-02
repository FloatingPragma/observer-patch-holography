"""Find closed paid paths, date the returns and bound the price of each leg."""

from collections import Counter, defaultdict
from functools import cache
from itertools import pairwise, product
from math import isqrt
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[2]
LAB = BASE / "capital/extended/forecast/transfer"
TEMPO = run_path(str(LAB / "tempo/read.py"))
Q = TEMPO["BOOK"]
CONTACT = run_path(str(BASE.parents[1] / "work_ruler/full_screen/contacts.py"))
SITES = CONTACT["CENTRES"]
_, READERS, RINGS, CHART, _ = Q["LAB"]["layout"](202)
NETWORK = {x: row[0] for x, row in CHART.items()}


@cache
def price(a, b):
    # Zero off the 52 stations. The denominator after 32 updates is 3^32.
    d = {a: 1, b: -1}
    p, den = {}, 1
    for _ in range(32):
        p = {
            x: den * d.get(x, 0) + sum(p.get(z, 0) for z in row)
            for x, row in NETWORK.items()
        }
        den *= 3
    energy = sum(
        y * (3 * y - sum(p.get(z, 0) for z in NETWORK[x])) for x, y in p.items()
    )
    lower = 2 * den * (p[a] - p[b]) - energy
    return isqrt(10**10 * lower // den**2)


def book(key, row):
    return Q["validate_release"](CHART, RINGS, key, row)[0]


def graphs(pages, passage):
    sent, got, payers, _ = TEMPO["A"]["ledger"](CHART, pages, set(CHART), 12)
    links = TEMPO["A"]["matched"](sent, got)
    directions = {(x, y) for x, y, k in links}
    assert len(directions) == 132 and directions == {
        (x, y) for x in NETWORK for y in NETWORK[x] if y in NETWORK
    }
    out = defaultdict(list)
    clock = []
    for (x, y, _), (i, j) in links.items():
        u, v = (x, i), (y, j)
        out[u].append(v)
        if passage(x, payers[u], y):
            clock.append((u, v))
    return out, clock, payers


def shortest(out, a, b):
    # Search both starting ends and all twelve intakes simultaneously.
    todo = [((x, i), False) for x in (a, b) for i in range(1, 13)]
    paths = {(u, t, u[0]): [u] for u, t in todo}
    queue = list(paths)
    for u, passed, start in queue:
        path = paths[u, passed, start]
        if passed and u[0] == start:
            return path
        other = b if start == a else a
        for v in out[u]:
            label = (v, passed or v[0] == other, start)
            if label not in paths:
                paths[label] = path + [v]
                queue.append(label)
    raise AssertionError("No return in twelve intakes")


def reverse(out, path):
    current = path[0]
    for i, (a, _) in enumerate(reversed(path[:-1])):
        candidates = [v for v in out[current] if v[0] == a]
        if not candidates:
            return i
        (current,) = candidates
    return len(path) - 1


def date(clock, path, mask):
    # Hold out the individual transfers, or every use of their directions.
    graph = defaultdict(list)
    omitted = set(pairwise(path))
    directions = set(pairwise(x for x, i in path))
    for u, v in clock:
        if mask == 1 and (u, v) in omitted:
            continue
        if mask == 2 and (u[0], v[0]) in directions:
            continue
        graph[u].append((v, 1))
        graph[v].append((u, -1))
    elapsed = TEMPO["walk"](graph, path[0]).get(path[-1])
    assert elapsed in (None, len(path) - 1)
    return elapsed is not None


def verify():
    physical = CONTACT["nearby"](16)
    assert len(NETWORK) == 52 and all(
        set(row) == set(physical[x]) for x, row in NETWORK.items()
    )
    assert SITES == tuple(r[0] for r in READERS)
    raw = Q["load"]()
    blank = book("---", raw["202/0"]["---"])
    _, passage, _, _ = TEMPO["calibrate"](CHART, READERS, blank)
    bills = run_path(str(LAB / "balance/ten/read.py"))["check"]()
    counts = Counter()
    held = Counter()
    routes = set()
    for s in (0, 1):
        for key in ["---", *map("".join, product("fo", repeat=3))]:
            out, clock, payers = graphs(book(key, raw[f"202/{s}"][key]), passage)
            paths = [shortest(out, a, b) for a, b in pairwise(SITES)]
            if key == "---":
                assert [len(p) - 1 for p in paths] == [16, 16]
                continue
            mismatches = 0
            for j, path in enumerate(paths):
                a, b = READERS[j : j + 2]
                different = (a[1] in payers[a[0], 1]) != (b[1] in payers[b[0], 1])
                mismatches += different
                m = len(path) - 1
                assert m == 12 - 2 * different == 2 * (path[-1][1] - path[0][1])
                assert path[0][0] == (b if different else a)[0]
                assert reverse(out, path) == 2 * different
                route = tuple(x for x, i in path)
                routes.add(route)
                assert 4 * sum(price(x, y) for x, y in pairwise(route)) > 322000 * m
                counts[m] += 1
                for mask in range(3):
                    held[mask] += date(clock, path, mask)
            long, short, _ = map(sum, zip(*bills[key], strict=True))
            assert long - 66 == short - 8 == mismatches
            echo = [(65180, 1), (65171, 2), (65180, 2)]
            assert all(y in out[x] for x, y in pairwise(echo))
            assert date(clock, echo, 2)
            assert 4 * price(65180, 65171) > 322500
            for u, c, _, _ in READERS[1:]:
                first = 1 if c in payers[u, 1] else 3
                for i in range(first, 12, 4):
                    trial = [(u, i), (c, i + 1), (u, i + 1)]
                    assert all(y in out[x] for x, y in pairwise(trial))
                    assert len(payers[c, i + 1]) == len(out[c, i + 1]) == 3
                    assert date(clock, trial, 2)
                assert 4 * price(u, c) > (323100 if u == 65180 else 322100)
    assert (
        len(routes) == 4
        and counts == {10: 16, 12: 16}
        and held == {0: 32, 1: 28, 2: 24}
    )
    print(
        "Shortest loops",
        counts,
        "dated with full, held transfers, held directions",
        held,
    )
    for route in sorted(routes):
        print(
            route,
            "cT lower bound in 1e-5 units",
            4 * sum(price(x, y) for x, y in pairwise(route)) // (len(route) - 1),
        )
    print(
        "65180 round trip via 65171, lower bound in 1e-5 units", 4 * price(65180, 65171)
    )
    for u, c, _, _ in READERS[1:]:
        print(u, "via companion", c, "lower bound in 1e-5 units", 4 * price(u, c))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
