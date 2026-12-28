"""Recover the three release tracks, bound every ordering and test the shutters."""

import argparse
from collections import Counter
import gzip
from itertools import combinations, pairwise, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
JUNCTION = HERE.parents[1] / "confinement/junction"
SURVEY = runpy.run_path(str(JUNCTION / "read.py"))


def tickets(raw, chart, priority):
    sent, got = Counter(), Counter()
    for key, hexword in raw.items():
        u = int(key)
        for b in bytes.fromhex(hexword):
            assert b < 6
            if b < 3:
                sent[u, chart[u][b]] += 1
            else:
                got[priority[u][b - 3], u] += 1
    assert got == {k: v for k, v in sent.items() if k[1] is not None}
    return sent


def trace(raw, chart, priority):
    edges = tickets(raw, chart, priority)
    paths = []
    for u in sorted(chart[5]):
        line = [5, u]
        while line[-1] != 4:
            (nxt,) = [v for v in chart[line[-1]] if edges[line[-1], v] > 0]
            assert nxt not in line
            line.append(nxt)
        paths.append(line)
    assert sum((Counter(pairwise(line)) for line in paths), Counter()) == edges
    assert sum(len(line) - 2 for line in paths) == len(
        set().union(*(line[1:-1] for line in paths))
    )
    return paths


def bottleneck(paths, chart):
    distance = [SURVEY["distances_from"](u, chart) for u in range(len(chart))]
    end = tuple(len(p) - 1 for p in paths)
    best = {}
    for position in product(*(range(n + 1) for n in end)):
        sites = [line[i] for line, i in zip(paths, position, strict=True)]
        diameter = max(distance[u][v] for u, v in combinations(sites, 2))
        previous = []
        # Enlarging the feasible set allows any nonempty set of paths to
        # advance a single contact, including coincident independent events.
        for step in product((0, 1), repeat=3):
            if any(step) and all(a >= b for a, b in zip(position, step)):
                p = tuple(a - b for a, b in zip(position, step))
                previous.append(best[p])
        best[position] = max(diameter, min(previous, default=0))
    return best[end], len(best)


def panel(banks, calibration):
    chart = SURVEY["survey"](calibration)
    priority = calibration["priority"]
    paths = trace(banks["7/three"]["release"], chart, priority)
    # Bits name shutter stations; infer the paths themselves from the books.
    bits = {3: 1, 19: 2, 25: 4}
    assert {p[2] for p in paths} == set(bits)
    worst, orders = bottleneck(paths, chart)
    assert (worst, orders) == (4, 216)
    summaries = []
    for mask in range(8):
        blank = banks[f"{mask}/blank"]
        assert not any(blank.values())
        row = banks[f"{mask}/three"]
        pre = tickets(row["prepare"], chart, priority)
        assert pre == Counter((line[1], 5) for line in paths)
        early = tickets(row["at5"], chart, priority)
        assert early == Counter((5, line[1]) for line in paths)
        expected = Counter()
        for line in paths:
            n = len(line) if mask & bits[line[2]] else 3
            expected.update(pairwise(line[:n]))
        release = tickets(row["release"], chart, priority)
        assert release == expected
        observed = bytes.fromhex(row["release"].get("4", ""))
        assert all(3 <= b < 6 for b in observed)
        arrivals = [priority[4][b - 3] for b in observed]
        assert set(arrivals) == {line[-2] for line in paths if mask & bits[line[2]]}
        assay = tickets(row["at4"], chart, priority)
        assert all(u == 4 for u, _ in assay)
        assert assay.total() == len(arrivals) == mask.bit_count()
        later = tickets(row["after"], chart, priority)
        sink = sum(n for (_, v), n in later.items() if v is None)
        assert sink == len(arrivals) and row["final4"] == {}
        # The first resumed issues at 4 exhaust exactly the accepted surplus.
        word = bytes.fromhex(row["after"].get("4", ""))
        assert list(word[: len(arrivals)]) == list(
            bytes.fromhex(row["at4"].get("4", ""))
        )
        summaries.append(
            {
                "mask": mask,
                "firstPayableAt5": early.total(),
                "firstPayersAt4": sorted(arrivals),
                "payableAt4": assay.total(),
                "transfersToArrival": release.total(),
                "laterPayments": later.total(),
                "collected": sink,
                "finalPayableAt4": 0,
            }
        )
    return {
        "paths": paths,
        "smallestMaximumDiameter": worst,
        "positionTriples": orders,
        "settings": summaries,
    }


def check():
    original = json.loads(gzip.decompress((JUNCTION / "books.json.gz").read_bytes()))
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    ordinary = panel(raw["ordinary"], original["ordinary"])
    assert ordinary == panel(raw["reversed"], original["reversed"])
    return {"arms": sum(len(r) for r in raw.values()), **ordinary}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = json.dumps(check(), sort_keys=True, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.record:
        out.write_text(result)
    assert out.read_text() == result
    print(
        "32 releases and blanks, every allowed branch ordering and both junction readings verified."
    )
