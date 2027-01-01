"""Two positive sums on one ordinary train at W. No simulator needed to read."""

import csv
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "check.py"))
W = T["W"]
LAB = T["SOURCE"].parent.parent / "retained_source/shell_balance/marker_flights"
F = run_path(str(LAB / "read.py"))
ORIGINAL = "a0b7315fd015f858b71d275bb862f7b291f4d9924158c5674adab8c3540e2bb2"
EXTRA = "d68be34b9df477575eaee5cb4601e0a20e8b14505cd9800db36e3cfda4ce212c"


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def acquire(old, width):
    # Same four completed sweeps and single-grant calls as marker_flights/radar.py.
    lab = run_path(str(LAB / "acquire.py"))
    rig = lab["RIG"]["prepare"](width)
    bank, _ = rig["source_bank"](rig["sources"]["02"])
    for _ in range(4):
        for visitor in rig["groups"][-1]:
            bank = rig["fund"](bank, [visitor])
    roster, collector = {}, set()
    launch = lab["instrument"](rig, roster, collector)
    flights = []
    i = rig["loc"](W)
    for j in range(30):
        clock = [int(bank.credit[i]), int(bank.debit[i])]
        bank, plain = launch(bank, W, 1, {})
        if j < 24:
            row = old["rows"]["02"]["flights"][j]
            assert row["clock"][str(W)] == clock and row["plain"] == plain
        else:
            flights.append([clock, plain])
    assert not collector
    for home in roster.values():
        home["doors"] = list(home["doors"])
    for u in roster.keys() & old["roster"].keys():
        assert roster[u] == old["roster"][u]
    return {
        "extra": {u: v for u, v in roster.items() if u not in old["roster"]},
        "flights": flights,
    }


def excursions(old, new):
    arm = old["rows"]["02"]
    assert arm["w"] == W and len(arm["flights"]) == 24 and len(new["flights"]) == 6
    assert old["roster"].keys().isdisjoint(new["extra"])
    roster = old["roster"] | new["extra"]
    flights = [(r["clock"][str(W)], r["plain"]) for r in arm["flights"]]
    credit, debit = 5, 8
    paths = {}
    extra = 0
    for j, (clock, row) in enumerate(flights + new["flights"], 1):
        assert clock == [credit, debit] and row["loss"] == 0
        edges = F["flight"](W, row, roster, old["collector"])
        if j > 24:
            extra += len(edges)
        assert all(tag == 0 for u, v, tag in edges)
        path = (W,) + tuple(v for u, v, tag in edges)
        visits = [i for i, u in enumerate(path) if u == W]
        for n, (a, b) in enumerate(pairwise(visits), 1):
            paths[j, n] = path[a : b + 1]
        credit += len(visits) - 1
        debit += sum(u == W for u, v, tag in edges)
    assert extra == 249 and credit == 50
    assert len(paths) == 45 and len(set(paths.values())) == 33
    assert list(paths)[-1] == (30, 6)
    return paths


def check_paths(paths):
    steps = {k: Counter(T["steps"](p)) for k, p in paths.items()}
    left = ((15, 1), (18, 2), (21, 2), (30, 6))
    right = ((21, 1), (3, 1), (2, 2), (14, 2))

    def cancel(a, b, totals):
        x = sum((steps[i] for i in a), Counter())
        y = sum((steps[i] for i in b), Counter())
        assert len(a) == len(b) and (x.total(), y.total()) == totals
        assert x > y and all(len(step) == 3 for step in x - y)
        print("Surplus turns", (x - y).total())

    cancel(left, right, (74, 20))
    cancel(
        left + ((10, 1), (14, 3), (21, 4)), right + ((7, 1), (28, 1), (30, 1)), (98, 38)
    )

    # Integer costs in eighths. All launches and unlisted turns cost eight.
    homes = {u for p in paths.values() for u in p}
    ids = {("W" if u == W else str(u)[-6:]): u for u in homes}
    assert len(ids) == len(homes)
    costs = {}
    with (HERE / "thirty.csv").open() as file:
        rows = csv.reader(file)
        assert next(rows) == ["from", "via", "to", "prefix", "full", "variable"]
        for u, v, w, x, y, z in rows:
            key = ids[u], ids[v], ids[w]
            value = int(x), int(y), int(z)
            assert key not in costs and min(value) >= 8
            costs[key] = value
    assert costs.keys() <= set().union(*steps.values())
    for col in (0, 1, 2):
        times = [
            sum(n * costs.get(k, (8, 8, 8))[col] for k, n in c.items())
            for c in steps.values()
        ]
        if col == 0:
            assert times == [166 * 8] * 44 + [226 * 8]
        elif col == 1:
            assert (min(times), max(times)) == (169 * 4, 98 * 8)
        else:
            # Fill each shortfall to 730 eighths on internal turns alone.
            for t, p in zip(times, paths.values(), strict=True):
                assert 0 <= 730 - t <= (len(p) - 2) * 27
    print("One train, 45 returns, 33 paths, sharp spread 27/2, tie at variation 27/8")


def check(native=False):
    old = archive(LAB / "radar.json.gz", ORIGINAL)
    new = archive(HERE / "thirty.json.gz", EXTRA)
    if native:
        for width in (14, 18):
            assert acquire(old, width) == new
    check_paths(excursions(old, new))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. --native also repeats the releases.")
    check(bool(sys.argv[1:]))
