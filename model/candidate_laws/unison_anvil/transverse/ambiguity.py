"""What can the two receipts identify without hand labels or route records?"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import sys
from .audit import bounds, witness
from ...unison_tally.meters import require


def squared(readings):
    """Tight rational bounds before any comparison with a hand or reserve."""
    (_, a, c), (_, b, d) = readings
    y, p = sorted((abs(a), abs(b)))
    left = max(bounds(c)[0], bounds(d)[0])
    right = min(bounds(c)[1], bounds(d)[1])
    require(0 < y < p and 0 < left <= right, "expected a resolved pair")

    def value(x, z, w):
        v = (x * x - z * z - w * w) / (2 * w)
        require(v > z, "positive weight")
        return v * v - z * z

    # V and m² increase with p and decrease with y and W where V > y.
    return (
        value(bounds(p)[0], bounds(y)[1], right),
        value(bounds(p)[1], bounds(y)[0], left),
    )


def cover(intervals):
    """Minimum common weight count for individual intervals, without labels."""
    groups = []
    for i, (lo, hi) in sorted(enumerate(intervals), key=lambda r: r[1][1]):
        if not groups or groups[-1][1] < lo:
            groups.append([lo, hi, []])
        groups[-1][0] = max(lo, groups[-1][0])
        groups[-1][2].append(i)
    return groups


def crossed(events, m2):
    """Deliberately break source association within one release."""
    c = Counter()
    for a, b in combinations(events, 2):
        for x, y in product(a["readings"], b["readings"]):
            if x[0][0] == y[0][0] or abs(x[1]) == abs(y[1]):
                continue
            c["crossed"] += 1
            if abs(x[2] - y[2]) > 1:
                continue
            c["common_work"] += 1
            if witness((x, y), m2):
                c["witness"] += 1
                c["different_source_homes"] += int(a["source"][0] != b["source"][0])
    return c


def analyze(data):
    intervals, hands = [], []
    wrong = Counter()
    for key, case in data["cases"].items():
        if not key.startswith("cross-"):
            continue
        hand = key.split("/")[1]
        require(hand in ("spindle", "loom"), "unknown hand")
        events = case["scale"]["events"]
        for e in events:
            lo, hi = squared(e["readings"])
            a, b = e["scale"]["m"]
            require(0 < a and F(a) ** 2 <= lo <= hi <= F(b) ** 2, "weight enclosure")
            intervals.append((lo, hi))
            hands.append(hand)
        wrong.update(crossed(events, F(3, 16) if hand == "spindle" else F(1, 4)))
    groups = cover(intervals)
    return dict(
        crossed=dict(wrong),
        groups=[
            dict(squared=[str(lo), str(hi)], hands=dict(Counter(hands[i] for i in ids)))
            for lo, hi, ids in groups
        ],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            analyze(json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))),
            indent=2,
            sort_keys=True,
        )
    )
