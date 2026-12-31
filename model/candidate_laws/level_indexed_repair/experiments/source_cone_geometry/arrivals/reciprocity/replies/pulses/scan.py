"""Check both device orientations against all declared ordinary record windows."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "period.py"))
PIN = "049361349cc3db8ae97199bd4719f8a14d7c4d44b40f57d6f559227a985e5b31"


def readings(row, key, h, l, r):
    priority = row["priority"][str(h)]
    labels = {l: "L", r: "R"}
    names, intakes = [], []
    n, opened = 0, False
    for v in bytes.fromhex(row["trials"][key]["words"][str(h)]):
        op = v % 8
        if op < 3:
            opened = False
        else:
            n += int(not opened)
            opened = True
            u = priority[op-3]
            if u in labels:
                names.append(labels[u])
                intakes.append(n)
            if len(names) == 1024:
                break
    return "".join(names), intakes


def locations(near, sink):
    # Work outwards from each reader, independently of the walk from the drains.
    for h, adjacent in near.items():
        sides = [u for u in adjacent if u in near and
                 any(v in near and sink in near[v] for v in near[u] if v != h)]
        if len(sides) >= 2:
            assert len(sides) == 2 and sink not in adjacent
            yield h, *sorted(sides)


def score(table, reading, skip, count):
    names, groups = reading
    size = len(next(iter(table)))
    sample = names[skip:skip+size]
    forecast = P["predict"](table, sample, count)
    if forecast is None:
        return None
    start = skip + size
    assert start+count <= len(names)
    matched = 0
    for i, (letter, _) in enumerate(forecast):
        if names[start+i] != letter:
            break
        matched += 1
    together = all((forecast[i][1] == forecast[i-1][1]) == (groups[start+i] == groups[start+i-1])
                   for i in range(1, count))
    return matched, together


def check():
    raw = (HERE / "ordinary.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    rows = json.loads(gzip.decompress(raw))
    assert [(r["seed"], r["reverse"]) for r in rows] == [
        (seed, flip) for seed in (9239, 79333) for flip in (False, True)]
    for cells, period, bound in ((P["LEFT"], 8, 9), (P["RIGHT"], 21, 32), (P["LONG"], 144, 7)):
        assert P["prove"](cells, period, P["REFLECTED"]) == bound
    tables = {(rev, long, mirror): P["calibrate"](rev, long, mirror)
              for rev in (False, True) for long in (False, True) for mirror in (False, True)}
    result = {len(next(iter(table))): Counter() for table in tables.values()}
    mapping = P["MIRROR"]
    for row in rows:
        near = {int(k): v for k, v in row["near"].items()}
        for u, ports in P["REFLECTED"].items():
            assert near[mapping[u]] == [mapping.get(v, v) for v in ports]
        sites = list(locations(near, row["sink"]))
        assert len(sites) == 30
        for long, key, skip, n in ((False, "short", 80, 400), (True, "long", 20, 249)):
            table = tables[not row["reverse"], long, True]
            for i in range(8 if long else 1):
                measured = readings(row, f"{key}/{i}", 527, 524, 520)
                assert score(table, measured, skip, n) == (n, True)
            for h, x, y in sites:
                for l, r in ((x, y), (y, x)):
                    reading = readings(row, "ordinary", h, l, r)
                    priority = row["priority"][str(h)]
                    rev = priority.index(l) > priority.index(r)
                    for reflected in (False, True):
                        table = tables[rev, long, reflected]
                        size = len(next(iter(table)))
                        totals = result[size]
                        slots = len(reading[0])-size-n+1
                        assert slots > 0
                        totals["windows"] += slots
                        for i in range(slots):
                            outcome = score(table, reading, i, n)
                            if outcome is None:
                                continue
                            m, together = outcome
                            totals["calibrated"] += 1
                            totals["best"] = max(totals["best"], m)
                            totals["all"] += m == n
                            totals["with_groups"] += m == n and together
    return {k: dict(v) for k, v in result.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions and run without arguments.")
    print(check())
