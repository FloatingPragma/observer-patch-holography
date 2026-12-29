"""Locate all ternary increments along the matched odd-lane work flights."""

from collections import Counter, defaultdict
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
RING = PI / "joint/pair_line/ring"
match = runpy.run_path(str(HERE.parent / "read.py"))["match"]
meter = runpy.run_path(str(RING / "read.py"))["meter"]


def read(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def observe(data, calibration, reference, priority):
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    corners = ring[1::2]
    arm = data["priorities"][priority]
    roster = arm["roster"]
    full = reference["rosters"][priority]
    # Collar truncation outside the assay must not change a working site's menus.
    assert all(row == full[name] for name, row in roster.items())
    q, offsets = meter(full, calibration["support"], calibration["reporters"])
    assert len(q) == 36 and len(offsets) == 85
    assert [q.get(u, 0) % 3 for u in ring] == [0, 2, 0, 1, 0, 2]
    land, local_agrees, together, terminal = (Counter() for _ in range(4))
    cuts = Counter()
    reports = defaultdict(list)
    for initial, starts in zip(
        product(range(3), repeat=6), arm["flights"], strict=True
    ):
        for source, code in zip(corners, starts, strict=True):
            path = match(arm["books"][code], roster, sites, source, initial)
            sign = q[source] % 3
            signed = Counter({source: sign})
            visits = Counter({source: 1})
            for k, (u, v) in enumerate(zip(path, path[1:]), start=1):
                amount = q.get(v, 0)
                signed[u] -= amount
                signed[v] += amount
                assert sum(signed.values()) % 3 == sign
                support = {station: n % 3 for station, n in signed.items() if n % 3}
                if v in rim:
                    terminal[source, v, tuple(sorted(support.items()))] += 1
                    break
                if v in corners:
                    assert k % 2 == 0
                    step = k // 2
                    visits[v] += 1
                    assert all(signed[z] % 3 == (q[z] * visits[z]) % 3 for z in corners)
                    key = source, step, v
                    land[key] += 1
                    reports[v].append(
                        (tuple(signed[z] % 3 for z in ring), sign, sum(initial) % 3)
                    )
                    if v != source:
                        ball = {v, *roster[str(v)][0]}
                        if sum(support.get(z, 0) for z in ball) % 3 == sign:
                            cuts["net", step] += 1
                        if support.keys() <= ball:
                            cuts["whole", step] += 1
                    if support.get(v) == sign:
                        local_agrees[key] += 1
                    if support == {v: sign}:
                        together[key] += 1
    return land, local_agrees, together, terminal, reports, cuts


def merged(reports, panel):
    result = defaultdict(set)
    for readings, sign, _ in reports:
        result[tuple(readings[i] for i in panel)].add(sign)
    return result


def sign_panel(reports):
    # Complete finite enrollment. These are classifiers on signed *changes*
    # at a cut on matched copies; no issue history or source id enters a key.
    for n in (1, 2, 3):
        distinct = [
            panel
            for panel in combinations(range(6), n)
            if all(len(s) == 1 for s in merged(reports, panel).values())
        ]
        assert distinct == ([(2, 3, 4)] if n == 3 else [])
    calibration = [row for row in reports if row[2] != 0]
    validation = [row for row in reports if row[2] == 0]
    known = merged(calibration, (2, 3, 4))
    ok = missing = 0
    for row, sign, _ in validation:
        key = row[2:5]
        if key in known:
            assert known[key] == {sign}
            ok += 1
        else:
            missing += 1
    assert (len(reports), len(calibration), ok, missing) == (499, 331, 166, 2)
    # The arriving corner and its own two ring neighbours have aliases.
    assert any(len(s) > 1 for s in merged(reports, (4, 5, 0)).values())


def main():
    data = read(HERE / "books.json.gz")
    reference = read(RING / "books.json.gz")
    assert data["ring"] == reference["ring"] and data["rim"] == reference["rim"]
    calibration = read(PI / "joint/recurring_charge/books.json.gz")
    studies = [observe(data, calibration, reference, priority) for priority in (0, 1)]
    assert studies[0] == studies[1]
    land, local, together, terminal, reports, cuts = studies[0]
    corners = data["ring"][1::2]
    totals = [324, 117, 40, 13, 4, 1]
    matching = [[81, 18, 7, 2, 1, 0], [0, 18, 8, 4, 2, 0], [81, 45, 13, 5, 1, 0]]
    assert not together
    assert sum(terminal.values()) == 729 * 3
    for (src, last, distribution), n in terminal.items():
        assert n > 0 and dict(distribution) != {last: 1 if src == corners[1] else 2}
    for i, src in enumerate(corners):
        assert [land[src, 1, v] for v in corners] == [
            162 if v == src else 81 for v in corners
        ]
        assert [land[src, n, src] for n in range(1, 7)] == [162, 54, 20, 6, 2, 1]
        for n in range(1, 7):
            assert sum(land[src, n, v] for v in corners) == totals[n - 1]
            assert sum(local[src, n, v] for v in corners) == matching[i][n - 1]
    assert cuts == {("net", 3): 6, ("net", 4): 8, ("net", 5): 4}
    sign_panel(reports[corners[2]])
    print("The signed starts repeat the 162,54,20,6 work returns per 729.")
    print(
        "18 other-corner neighbourhoods reproduce the net source sign; all leave nonzero changes elsewhere."
    )
    print(
        "At 32676864 a three-reporter panel separates both source signs in all 499 visits. Two reporters cannot."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
