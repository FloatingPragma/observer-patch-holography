"""Test fixed optical return maps on exact positive stamps of one caller clock."""

from collections import defaultdict
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
drift = run_path(str(HERE.parent / "read.py"))


def strongest_peak(groups):
    best, witness = 0, None
    for group in groups.values():
        for index in range(1, len(group) - 1):
            middle = group[index]
            first = min(group[:index], key=lambda trip: trip.duration)
            last = min(group[index + 1:], key=lambda trip: trip.duration)
            gap = middle.duration - 1 - max(first.duration, last.duration)
            if gap > best:
                best, witness = gap, (first, middle, last)
    return best, witness


def strongest_crossings(groups):
    """Find four disjoint duration windows alternating around one fixed threshold."""
    best, witness = 0, None
    for group in groups.values():
        if len(group) < 4:
            continue
        levels = sorted({trip.duration for trip in group})
        # slow is an upper endpoint. fast-1 is a lower endpoint. All allowed
        # positions of each launch within that caller credit preserve the signs.
        for slow in levels:
            for fast in reversed(levels):
                gap = fast - 1 - slow
                if gap <= best:
                    break
                sequence = []
                previous = 0
                for trip in group:
                    sign = 1 if trip.duration >= fast else -1 if trip.duration <= slow else 0
                    if sign and sign != previous:
                        sequence.append(trip)
                        previous = sign
                    if len(sequence) == 4:
                        best, witness = gap, (sequence, F(slow + fast - 1, 2))
                        break
    return best, witness


def analytic_controls():
    # Bounded one-interval clock t = z/(1+z), fixed +1/10 optical return.
    def stretch(z):
        optical = z / (1 + z) + F(1, 10)
        return optical / (1 - optical) / z
    assert [stretch(z) for z in (F(1, 4), F(1), F(4))] == [F(12, 7), F(3, 2), F(9, 4)]
    # Another increasing projective map permits one peak of *positive* delays.
    assert [(5 * z - 1) / ((1 + z) * z) for z in (F(1, 3), F(1), F(2))] == [
        F(3, 2), F(2), F(3, 2)]


def inspect(key, row):
    trips = drift["match"](row["shots"]["marked"]["endpoints"])
    assert trips == drift["match"](row["shots"]["erased"]["endpoints"])
    groups = defaultdict(list)
    for trip in trips:
        groups[trip.incoming].append(trip)
    peak, three = strongest_peak(groups)
    gap, four = strongest_crossings(groups)
    print(f"{key}: {len(trips)} exact trips; peak margin {peak}; four-window gap {gap}.")
    if four:
        samples, threshold = four
        assert len({s.incoming for s in samples}) == 1
        assert all(a.issued < b.issued for a, b in zip(samples, samples[1:]))
        sides = [1 if s.duration - 1 > threshold else -1 for s in samples]
        assert all((s.duration - 1 > threshold) if side > 0 else (s.duration < threshold)
                   for s, side in zip(samples, sides, strict=True))
        assert all(a == -b for a, b in zip(sides, sides[1:]))
        if key in ("far", "near"):
            print("  Peak (S issue, T receipt, S return):", [s.dates() for s in three])
            print("  Threshold:", threshold, "trips:", [s.dates() for s in samples])
    return len(trips), peak, gap


def main():
    analytic_controls()
    expected = {
        "far": (27, 9, 9), "near": (102, 3, 3), "L0/depth-5": (3, 0, 0),
        "L1/depth-5": (153, 3, 3), "L1/depth-11": (22, 1, 1),
        "L2/depth-5": (293, 7, 7), "L2/depth-23": (78, 2, 2),
        "L3/depth-5": (175, 2, 2), "L3/depth-47": (206, 5, 5),
    }
    measured = {}
    for filename in (drift["RADAR"] / "books.json.gz", HERE.parent / "whole-books.json.gz"):
        rows = json.loads(gzip.decompress(filename.read_bytes()))["rows"]
        for key, row in sorted(rows.items()):
            measured[key] = inspect(key, row)
    assert measured == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
