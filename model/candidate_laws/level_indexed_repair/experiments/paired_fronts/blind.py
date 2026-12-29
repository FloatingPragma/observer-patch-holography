"""Only the group at which the detector had all launch marks enters an inverse."""

from collections import Counter, defaultdict
from functools import lru_cache
import gzip
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
R = runpy.run_path(str(HERE / "read.py"))
LOCAL = R["local"]


def latch(raw, required):
    """Stop as soon as the local record has every required bit."""
    data = bytes.fromhex(raw)
    assert data and data[0] % 8 < 3
    known, credit = data[0] >> 3, 0
    for byte in data:
        if byte % 8 >= 3:
            credit += 1
            known |= byte >> 3
        if known & required == required:
            return (credit+2)//3
    return None


def invert(x, y, z, u, v):
    """Input X, Y, Z, U, V relative to the calibration. W stays hidden."""
    if None in (x, y, z, u, v) or x < -u or y < -v:
        return None
    if z == u+v:
        pair = ((-u, -v), (x, y))
    elif z == max(u-y, v-x):
        pair = ((-u, y), (x, -v))
    else:
        return None
    if any(LOCAL(p, (0, 0)) > 2 for p in pair):
        return None
    return tuple(sorted(pair))


def matched(x, y, z):
    """Use only the first three dates once the column is guaranteed."""
    return ((x, -z-x), (x, y))


def terminal(pair, position):
    return max(LOCAL(p, position) for p in pair)


def minimum(rows):
    """Worst number of adaptive queries for this six-detector family."""
    @lru_cache(None)
    def cost(ids, columns):
        if len(ids) == 1:
            return 0
        best = 7
        for c in columns:
            groups = defaultdict(list)
            for i in ids:
                groups[rows[i][c]].append(i)
            if len(groups) > 1:
                rest = tuple(k for k in columns if k != c)
                best = min(best, 1+max(cost(tuple(g), rest) for g in groups.values()))
        return best

    return cost(tuple(range(len(rows))), tuple(range(6)))


def measurement_table(key):
    with gzip.open(HERE / f"blind-{key}.json.gz") as f:
        data = json.load(f)
    base = R["load"](key)
    for k in ("law", "origin", "options", "panel", "beacons", "contacts", "physical", "baseline"):
        assert data[k] == base[k]
    panel = data["panel"]
    calibration = base if key != "thin" else R["load"]("3")
    points = R["calibrate"](calibration)
    centre = R["dates"](calibration["books"][str(data["origin"])][2])
    unit, = {R["group"](centre, bit) for bit in (1, 2, 4)}
    assert unit == 4
    stats = Counter()
    table = {}
    menu = combinations_with_replacement(panel, 2)
    for (a, b), trial in zip(menu, data["trials"], strict=True):
        settings, _, raw, _ = trial
        assert settings == ([a] if a == b else [a, b])
        # These settings are known by the local latch only.
        required = 8 if len(settings) == 1 else 24
        assert len(raw) == len(panel)+6
        readings = [latch(w, required) for w in raw]
        sensors = tuple(None if t is None else t-unit for t in readings[len(panel):])
        guess = invert(*sensors[:5])
        if guess is not None:
            stats["accepted"] += 1
            predictions = [terminal(guess, points[t]) for t in panel]
            stats["inside"] += sum(p == t for p, t in zip(predictions, readings))
            stats["sixth"] += max(sum(q) for q in guess) == sensors[5]
        # Score only after decoding the five scalars and forecasting the rest.
        actual = tuple(sorted((points[a], points[b])))
        stats["located"] += guess == actual
        stats["absent"] += readings.count(None)
        x, y, z, u, v, w = sensors
        same = actual[0][0] == actual[1][0]
        if x is not None and u is not None:
            stats["column"] += (x+u == 0) == same
        if same and None not in sensors[:3]:
            small = matched(x, y, z)
            stats["three"] += small == actual
            stats["spread"] += x+y+z == actual[1][1]-actual[0][1]
            stats["three_inside"] += sum(terminal(small, points[t]) == mark
                                         for t, mark in zip(panel, readings))
            stats["three_outside"] += (-x, x+z, x+y) == (u, v, w)
        table[actual] = sensors
    assert len(table) == 190
    return stats, table


def check(key):
    stats, table = measurement_table(key)
    if key == "thin":
        return stats
    assert stats == {"accepted": 190, "located": 190, "sixth": 190, "inside": 3610,
                     "three": 47, "three_inside": 893, "three_outside": 47,
                     "absent": 0, "column": 190, "spread": 47}, stats
    shared = {p: row for p, row in table.items() if p[0][0] == p[1][0]}
    assert len(shared) == 47 and len({row[:3] for row in table.values()}) == 68
    assert minimum(tuple(table.values())) == 5
    assert minimum(tuple(shared.values())) == 3
    for cols in combinations(range(6), 5):
        assert len({tuple(row[c] for c in cols) for row in table.values()}) == 190

    def distance(a, b):
        return max(abs(u-v) for u, v in zip(shared[a], shared[b], strict=True))

    for a, b in combinations(shared, 2):
        assert distance(a, b) == R["paired"](a, b) > 0
    centre = ((0, 0), (0, 0))
    assert Counter(distance(p, centre) for p in shared) == {0: 1, 1: 11, 2: 35}
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for case in ("3", "202", "thin"):
        print(case, check(case))
