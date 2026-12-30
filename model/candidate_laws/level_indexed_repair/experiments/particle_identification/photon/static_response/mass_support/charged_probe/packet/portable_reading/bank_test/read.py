"""Compare every paid catcher count and each proposed signed reading on the same flights."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
import json


HERE = Path(__file__).resolve().parent
PACKET = HERE.parents[1]
LAB = run_path(str(PACKET / "modes/read.py"))
ANCHORS = {1: -1, 3: 1, 5: -1}
BANKS = {
    -1: ((3, 3), (-3, -5), (0, 0), (8, 9), (-12, -12), (1, 0)),
    0: ((3, 3), (-3, -5), (0, 0), (5, 3), (0, 0), (-5, -3)),
    1: ((3, 3), (-3, -5), (0, 0), (-1, 0), (12, 12), (-8, -9)),
}
Y_COUNTS = (36, 36, 27, 27, 36, 36, 69, 69, 148, 148, 69, 69)


def calibration(paths, sites, chart):
    ring, forward, ends = sites[:6], sites[6:12], sites[12:]
    counts = []
    for i in range(6):
        assert set(chart[str(ring[i])][0]) == {
            ring[i - 1],
            ring[(i + 1) % 6],
            forward[i],
        }
        assert set(chart[str(forward[i])][0]) == {ring[i], *ends[2 * i : 2 * i + 2]}
        runs = paths[f"far/{i}"]
        assert len(runs) == 770
        arrivals = Counter(sites[path[-1]] for path in runs)
        assert set(arrivals) == set(ends)
        counts.append(tuple(arrivals[e] for e in ends))
    for i, row in enumerate(counts):
        left, right = counts[i - 1], counts[(i + 1) % 6]
        for c, r in enumerate(row):
            # Apply the two full-turn equations to each individual terminal counter.
            assert 8 * r == 3 * (left[c] + right[c]) + 770 * int(c // 2 == i)
    assert tuple(ends[8:10]) == (32674307, 32674309)
    assert tuple(ring[3:6]) == (33360896, 32674305, 32676864)
    assert counts[4] == Y_COUNTS
    return counts


def accounts(sites, chart, q, residue_offsets, terminals, counts):
    ring, others = sites[:6], sites[12:]
    given = dict(zip(others, (x for pair in terminals for x in pair), strict=True))
    gain = dict(given)
    totals = []
    for i, (u, row) in enumerate(zip(ring, counts, strict=True)):
        total = sum(n * given[v] for n, v in zip(row, others, strict=True))
        gain[u] = F(total, 770)
        totals.append(total)
    for u in sites[6:12]:
        gain[u] = sum(gain[v] for v in chart[str(u)][0]) / 3
    offsets = {}
    for u in sites[:12]:
        readings = [0]
        for v in chart[str(u)][0]:
            readings.append(readings[-1] + gain[u] - gain[v])
        assert readings.pop() == 0
        assert all(
            (n - m) % 3 == 0
            for n, m in zip(readings, residue_offsets.get(u, (0, 0, 0)), strict=True)
        )
        offsets[u] = readings
    assert all(gain[u] % 3 == q.get(u, 0) for u in sites)
    return gain, offsets, tuple(totals)


def paid_packet(data, gain, offsets):
    sites, chart, rows = data["sites"], data["chart"], data["rows"]
    histories = {}
    for index in (1, 3, 5):
        s, a, x, y = (sites[(index + k) % 6] for k in range(4))
        arm = rows[f"{index}/0/both"]
        quiet = LAB["panel"](rows[f"{index}/0/bypass"]["quiet"], chart)
        route, trail = LAB["track"](arm, quiet, chart, gain, offsets, s)
        assert route[:5] == [s, a, x, y, x]
        books = arm["science"]["cuts"]
        for cut, clock in zip(books[2:5], ((1, 0), (1, 1), (2, 1)), strict=True):
            dates = tuple(
                sum(b % 8 >= 3 for b in bytes.fromhex(cut["book"].get(str(u), "")))
                for u in (x, y)
            )
            assert len(cut["panel"]) == 24 and dates == clock
        h, g = gain[x], gain[y]
        assert h == ANCHORS[sites.index(x)]
        expected = ((h, 0), (h - g, g), (2 * h - g, g - h))
        assert [set(entry) - {x, y} for entry in trail[2:5]] == [set()] * 3
        assert tuple((d.get(x, 0), d.get(y, 0)) for d in trail[2:5]) == expected
        histories[index] = expected
    return histories


def caps(ring, q, sites, bound):
    # Harmonic extensions lie between the minimum and maximum terminal gain.
    # Enumerate only the three remaining residue-zero coordinates for a small independent bound.
    for evens in product(range(-3 * (bound // 3), bound + 1, 3), repeat=3):
        h = [evens[0], ring[1], evens[1], ring[3], evens[2], ring[5]]
        possible = True
        for i in range(6):
            pair_sum = 8 * h[i] - 3 * (h[i - 1] + h[(i + 1) % 6])
            u, v = sites[12 + 2 * i : 14 + 2 * i]
            possible &= any(
                (left - q.get(u, 0)) % 3 == 0
                and (pair_sum - left - q.get(v, 0)) % 3 == 0
                and abs(pair_sum - left) <= bound
                for left in range(-bound, bound + 1)
            )
        if possible:
            yield tuple(h)


def read():
    control = run_path(str(PACKET / "portable_reading/read.py"))
    assert control["inspect"]() == {33360896: 1, 32676864: -1, 33358336: -1}
    charge = LAB["PACKET"]["OLD"]["CHARGE"]
    q, residue_offsets = run_path(str(charge / "read.py"))["calibrate"](
        LAB["load"](charge / "books.json.gz")
    )
    static = LAB["load"](LAB["STATIC"] / "books.json.gz")
    paths, _, _ = LAB["RING"]["read_records"](static, LAB["RING"]["MOUNTS"])
    flight = LAB["load"](PACKET / "books.json.gz")
    sites, chart = flight["sites"], flight["chart"]
    assert sites == static["sites"] and all(
        chart[str(u)] == static["chart"][str(u)] for u in sites
    )
    counts = calibration(paths, sites, chart)
    ring = [0, -1, 0, 1, 0, -1]
    assert [q.get(u, 0) for u in sites[:6]] == [v % 3 for v in ring]
    for k, terminals in BANKS.items():
        gain, offsets, totals = accounts(
            sites, chart, q, residue_offsets, terminals, counts
        )
        expected = ring.copy()
        expected[4] = 3 * k
        assert totals == tuple(v * 770 for v in expected)
        assert sum(terminals[4]) == 24 * k
        assert max(abs(v) for pair in terminals for v in pair) == (12 if k else 5)
        assert paid_packet(flight, gain, offsets)[1] == (
            (1, 0),
            (1 - 3 * k, 3 * k),
            (2 - 3 * k, 3 * k - 1),
        )
    assert not list(caps(ring, q, sites, 4)) and list(caps(ring, q, sites, 5)) == [
        tuple(ring)
    ]
    assert {h[4] for h in caps(ring, q, sites, 11)} == {0}
    assert {h[4] for h in caps(ring, q, sites, 12)} == {-3, 0, 3}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    counts = read()
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "packet-two-catcher-calibration" and deck["rows"] == ["OW-01"]
    assert all((HERE / panel["evidence"]).is_file() for panel in deck["frames"])
    assert [[v["value"] for v in panel["values"]] for panel in deck["frames"]] == [
        ["770", str(counts[4][8])],
        ["2, −1", "−1, 2"],
        ["12", "24"],
    ]
    print(
        "All 72 terminal counts reconstructed from 6 × 770 launches; Y row:", *counts[4]
    )
    print(
        "Three 24-site integer inventories and 36 door offsets match the residues and the paid X,Y cuts."
    )
    print(
        "Held predictions: outside-pair sum 24k; final X,Y = (2−3k, 3k−1). Sharp cutoff 12."
    )
