"""Compare measured v5 consultation thresholds with a fitted family of scalar diamonds."""

import argparse
import json
from bisect import bisect_left
from fractions import Fraction
from itertools import combinations, permutations
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v4.openwave.row_28 import expansion

from ..receivers import assess, spheres, stream

HERE = Path(__file__).resolve().parent
TARGETS = (1510014976, 1548243015, 1451666023)
# The previous shared-patch fit is supplied. Lengths are in thousandths.
MILLI = [
    (0, 0, 0),
    (530, 847, 0),
    (530, -645, 530),
    (530, -645, -530),
    (3727270, 0, 0),
    (3726528, 670, 0),
    (3728002, -681, 0),
    (4561776, 4314548, 0),
]
EMISSION = 3000
HORIZON = 10**12
PARENT = 14000
MARGIN = Fraction(1, 5000)


def extract(stage):
    path = stage / "v5-matched.bin"
    assert __debug__ and stream.digest(path) == assess.HASH
    a = np.memmap(path, mode="r", dtype=stream.ROW)
    chosen = [assess.record(a[bisect_left(a["k"], x)]) for x in TARGETS]
    assert tuple(v["key"] for v in chosen) == TARGETS
    return chosen


def fit(stops, dist, arrival, points=MILLI):
    assert len(stops) == len(dist) == len(arrival) == 7 and len(points) == 8
    shrink = Fraction(max(stops) ** 2, 2 * HORIZON)
    assert shrink < MARGIN
    windows = []
    for i, j in combinations(range(8), 2):
        if j == 7:
            tick = arrival[i] - EMISSION
            assert tick - 1 > EMISSION and 0 < arrival[i] <= stops[i]
        else:
            tick = dist[i][j]
            assert tick == dist[j][i]
        assert tick >= 1
        d2 = Fraction(
            sum((x - y) ** 2 for x, y in zip(points[i], points[j], strict=True)), 10**6
        )
        if not (tick - 1 + MARGIN) ** 2 < d2 < (tick - MARGIN) ** 2:
            raise ValueError(f"threshold at {i},{j}")
        windows.append([i, j, tick, str(d2)])
    for x, t in zip(points, [*stops, EMISSION], strict=True):
        assert t + 1 < PARENT and sum(k * k for k in x) < (1000 * (PARENT - t - 1)) ** 2
    # Count strict causal pairs by receiving event, including within one chain.
    pairs = sum(comb(n + 1, 2) for n in stops)
    for i, j in permutations(range(7), 2):
        pairs += sum(
            max(0, 1 + min(stops[i], last - dist[i][j])) for last in range(stops[j] + 1)
        )
    pairs += sum(n + 1 - t for n, t in zip(stops, arrival, strict=True))
    events = sum(n + 1 for n in stops) + 1
    # Numerical premises of the plane exclusion in prop:shared-patch.
    d = dist[0][4]
    assert all(
        dist[i][0] == 1 and dist[i][4] == d - 1 and arrival[i] == arrival[0] + 1
        for i in (2, 3)
    )
    assert dist[2][3] == 2 and arrival[0] - 1 > 2 * d and arrival[4] + d <= stops[0]
    q = Fraction(arrival[0] - 1 - arrival[4], d)
    wedge = q - Fraction(2, arrival[0] - 1)
    assert 1 > q > wedge > Fraction(1, 2)
    return {
        "positions_milli": [list(p) for p in points],
        "extra_time": EMISSION,
        "cut": -1,
        "parent_radius": PARENT,
        "min_de_sitter_radius": HORIZON,
        "max_gap_loss": str(shrink),
        "margin": str(MARGIN),
        "thresholds_and_squared_ranges": windows,
        "wedge_cosine_lower": str(wedge),
        "events": events,
        "comparable": pairs,
        "incomparable": comb(events, 2) - pairs,
    }


def stars(folder, level):
    pin, t, slot = spheres.read(folder, level)
    total = 0
    for c in range(len(t)):
        near = np.flatnonzero(t[c] == 1)
        if len(near) != 3:
            continue
        for a, b in permutations(near, 2):
            assert t[b, a] == 2 and slot[b, a] == slot[b, c]
        total += 1
    return {
        "level": level,
        "manifest_sha256": pin,
        "centres": total,
        "cross_deliveries": 6 * total,
        "minimum_timelike_in_convex_chart_with_multiplicity": 3 * total,
    }


def compare(records):
    pairs, table, hist = stream.inputs()
    ids = stream.PANEL
    pin = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    sources = {}
    legacy = (
        Path(expansion.__file__).resolve().parents[1] / "slice202/receipts/journals"
    )
    for name in ("histories.json", "exchanges.json"):
        h = stream.digest(stream.ROOT / "journals" / name)
        assert h == pin["files"][stream.SLICE + "/journals/" + name]["sha256"]
        assert h == stream.digest(legacy / name)
        sources[name] = h
    assert tuple(r["key"] for r in records) == TARGETS
    stops = [hist[k]["productive_ticks"] for k in ids]
    dist = table.tolist()
    first = records[0]["versions"]
    fit_data = fit(stops, dist, first)
    rows = [
        {
            "origin": r["key"],
            "arrivals": r["versions"],
            "load": r["load"],
            "ingress": r["ports"],
        }
        for r in records[1:]
    ]
    panel = {"offsets": list(ids), "direct_records": dist, "productive_ticks": stops}
    obstruction = expansion.bounds(panel, rows)
    relaxed = expansion.control(panel, rows)["extra"]
    cross = []
    for i, j in permutations(ids[1:4], 2):
        t, slot, load = pairs[j, i]
        assert pairs[ids[0], i][0] == pairs[j, ids[0]][0] == 1
        assert t == 2 and slot == pairs[j, ids[0]][1]
        cross.append([i, j, t, slot, load])
    return {
        "manifest_sha256": stream.PIN,
        "joined_sha256": assess.HASH,
        "journals": sources,
        "receivers": list(ids),
        "stops": stops,
        "source_readings": records,
        "fit": fit_data,
        "other_two_homes": obstruction,
        "control_extra_relation": relaxed,
        "neighbour_crossings": cross,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    p.add_argument("observations", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "certificate.json")
    args = p.parse_args()
    answer = compare(extract(args.stage))
    answer["spheres"] = [stars(args.observations, i) for i in range(1, 5)]
    args.out.write_text(json.dumps(answer, indent=2) + "\n")
    print(answer["fit"]["events"], answer["fit"]["comparable"], answer["spheres"])
