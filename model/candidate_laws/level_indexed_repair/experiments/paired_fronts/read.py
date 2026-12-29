"""Calibrate two arms with the opening beacons. Keep target dates out of the fit."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = ("3", "2", "reverse", "thin", "202")


def load(key):
    with gzip.open(HERE / f"fronts-{key}.json.gz") as f:
        data = json.load(f)
    assert data["law"] == "level_indexed_repair/0.1"
    return data


def dates(raw):
    """First receipt of each bit. An even emitter knows its own opening."""
    words = bytes.fromhex(raw)
    assert words and words[0] % 8 < 3
    seen = {1 << j: 0 for j in range(5) if words[0] >> (3+j) & 1}
    credit = 0
    for byte in words:
        assert byte % 8 < 6
        if byte % 8 >= 3:
            credit += 1
            for j in range(5):
                if (byte >> (3+j)) & 1:
                    seen.setdefault(1 << j, credit)
    return seen


def group(report, tag):
    return (report[tag]+2)//3


def chart(panel, origin, readings):
    centre = [group(readings[origin], tag) for tag in (1, 2)]
    return {u: tuple(group(readings[u], tag)-t for tag, t in zip((1, 2), centre))
            for u in panel}


def local(a, b):
    x, y = a[0]-b[0], a[1]-b[1]
    return max(abs(x), abs(y), abs(x+y))


def paired(a, b):
    return max(local(a[0], b[0]), local(a[1], b[1]))


def columns(points):
    return [(u, v) for u, v in product(points, repeat=2) if points[u][0] == points[v][0]]


def calibrate(data):
    panel = data["panel"]
    base = {u: dates(data["books"][str(u)][2]) for u in panel}
    return chart(panel, data["origin"], base)


def predict(origin, beacons, readings, bits):
    """Use only the two first beacons' probe dates and O's calibration."""
    return [tuple(group(readings[b], m)-group(readings[origin], tag)
                  for b, tag in zip(beacons[:2], (1, 2))) for m in bits]


def check(key):
    data = load(key)
    panel = data["panel"]
    origin = data["origin"]
    beacons = data["beacons"]
    reported = calibrate(data)
    # Give the control the benefit of the ordinary addresses even if its
    # own beacon readings no longer identify them.
    points = calibrate(load("3")) if key == "thin" else reported
    assert set(points.values()) == {(a, b) for a, b in product(range(-2, 3), repeat=2)
                                    if local((a, b), (0, 0)) <= 2}
    pairs = columns(points)
    assert len(pairs) == 75
    stats = Counter()
    stats["chart"] = sum(reported[u] == points[u] for u in panel)
    if key != "thin":
        for u in panel:
            baseline = dates(data["books"][str(u)][2])
            assert group(baseline, 4) == 4-sum(points[u])
    launch = {}
    for trial, expected in zip(data["trials"], pairs, strict=True):
        settings, _, raw, pages = trial
        readings = {u: dates(w) for u, w in zip(panel+beacons, raw, strict=True)}
        bits = [8] if len(settings) == 1 else [8, 16]
        assert chart(panel, origin, readings) == reported
        guess = predict(origin, beacons, readings, bits)
        stats["located"] += guess == [points[u] for u in settings]
        assert expected == (settings[0], settings[-1])
        a, b = (points[t] for t in expected)
        if key != "thin" and a[0] == b[0] == 0 and a[1] == -b[1] and a[1]:
            credit = max(readings[origin][8], readings[origin][16])
            assert (credit+2)//3 == abs(a[1])
            assert pages[panel.index(origin)] == (credit << 32) + origin + 1
            assert len(pages) == len(panel)+len(beacons)
            assert sum(v % (1 << 32) == origin+1 for v in pages) == 1
            stats["page"] += 1
        for p, tag in zip(guess, bits, strict=True):
            stats["beacon"] += group(readings[beacons[2]], tag) == (
                group(readings[origin], 4)-sum(p))
            stats["target"] += sum(group(readings[u], tag) == local(p, points[u])
                                   for u in panel)
        observed = {(u, v): max(group(readings[u], 8), group(readings[v], bits[-1]))
                    for u, v in pairs}
        for u, v in pairs:
            est = paired((guess[0], guess[-1]), (points[u], points[v]))
            stats["completed"] += observed[u, v] == est
        launch[expected] = observed
    if key != "thin":
        assert stats == {"chart": 19, "located": 75, "beacon": 131,
                         "target": 2489, "completed": 5625, "page": 4}, stats
    return stats, launch


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in CASES:
        print(case, check(case)[0])
