"""A matched calibration mixture tests the energy account of a split receiver."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
ERR = Q(2, 10**5)
NAMES = (
    "singlet_cuts",
    "split_mark",
    "band_cost",
    "slot_floor",
    "steady_floor",
    "rim_price",
    "last_price",
)


def electric(side):
    """All charge placements, irrespective of neutral order and colour."""
    squares = []
    for colours in combinations(range(10), 6):
        rest = sorted(set(range(10)) - set(colours))
        for lowers in combinations(rest, 2 if side == "N" else 1):
            field = 0 if side == "N" else -3
            total = 0
            for k in range(10):
                field += int(k in colours) - 3 * int(k in lowers)
                total += field**2
            assert field == 0
            squares.append(total)
    return min(squares), max(squares)


def lower(means, target):
    """Exact positive definiteness on the two launch lines."""
    a, b, u, v = means
    c = (a + b) / 2
    assert a > target and (a - target) * (b - target) > (u - c) ** 2 + (v - c) ** 2


def bounds(row, cost):
    """Bound the incoming C contrast, including independent frequency errors."""
    field, *signs = row
    assert len(signs) == 3 and field[:4] == field[4:]
    d = [sum(y[k + 4] - y[k] for y in signs) for k in range(4)]
    # Matrix row sum error < 4 times the scalar setting error.
    lower([Q(x, UNIT) for x in d], cost / Q(1570796, 10**6) + 4 * 6 * ERR)
    return d


def donor(row, least, p_hi, thresholds):
    """Lower bound on the split arm's mean active price from end interference."""
    floor = Q(least, 108)
    for y, threshold in zip(row[2:], thresholds, strict=True):
        m = Q(y[4], UNIT) + ERR
        d = Q(y[4] - y[0], UNIT) - 2 * ERR
        t = Q(threshold, 100000)
        assert d > 0 and 0 < 2 * t < m and d * d > 4 * t * (m - t)
        floor += Q(1570796, 10**6) * t / p_hi
    upper = (
        Q(row[0][0], UNIT)
        + ERR
        + Q(1570797, 10**6) * sum(Q(y[0], UNIT) + ERR for y in row[1:])
    )
    return floor, upper


def down(q):
    return q.numerator // q.denominator


def run():
    raw = {name: OUT.with_name(name + ".json").read_bytes() for name in NAMES}
    hashes = {name: sha256(v).hexdigest() for name, v in raw.items()}
    cuts, marks, band, slots, neutral, rim, top = map(json.loads, raw.values())
    assert marks["cuts_sha256"] == band["cuts_sha256"] == hashes["singlet_cuts"]
    assert slots["band_sha256"] == hashes["band_cost"]
    assert top["source"] == hashes["rim_price"]
    for name in ("steady_floor", "band_cost", "slot_floor"):
        assert rim["source"][name + "_sha256"] == hashes[name]
    assert all(t["unit"] == UNIT for t in (cuts, marks, band, neutral, rim))
    for item in (marks, band, slots, neutral, rim["source"]):
        for k in ("holders", "layers", "path_sha256", "manifest"):
            assert item[k] == cuts[k]
    assert cuts["layers"][2] == [4, 8, 0]
    result = dict(
        sources=hashes,
        manifest=cuts["manifest"],
        unit=UNIT,
        contacts=[
            [cuts["holders"][i + j] for j in range(2)] for i in cuts["layers"][2]
        ],
        error_denominator=40000,
        guides=5,
    )
    # Inherited bounds are tested in test_slot_floor and test_last_price.
    for side, active, long, f_min in (("N", 408, 109, 3005), ("P", 358, 77, 3123)):
        p = cuts[side]["stops"][2]["split"][0]
        lo, hi = Q(p, UNIT) - ERR, Q(p, UNIT) + ERR
        assert Q(1, 6) < lo < hi < Q(1, 2)
        d = bounds(marks[side][2][0], Q(active, 1000))
        least, most = electric(side)
        # pi/2 < 1.570797. Each active odd frequency is at most one.
        cap = (1000 * most + 107) // 108 + 4713
        f_max = {"N": 13300, "P": 12790}[side]
        assert max(top["caps"][side]) * 10 < f_max
        low = neutral["duration"] if side == "N" else rim["P_uniform"]
        assert low[0] - 400000 > f_min * 10**6
        assert low[1] - low[0] > 800000
        rows = {}
        for name, incident, width in (
            ("active", active, cap),
            ("duration", long, f_max - f_min),
        ):
            rows[name] = dict(
                incident_min=incident,
                width_max=width,
                excess_min=(200 * incident - width) // 200,
                receiver_width_min=200 * incident - width,
            )
        thresholds = (2397, 2402) if side == "N" else (3042, 579)
        a, plain = donor(marks[side][2][0], least, hi, thresholds)
        swap, extra = Q(8, 25), Q(12, 25)
        rows["cyclic"] = dict(
            active_donor_min=down(1000 * a),
            active_line_max=1 + down(1000 * plain),
            active_gain_min=down(swap * 1000 * (a - plain) + extra * active),
            duration_gain_min=down(long * (swap / (2 * hi) + extra)),
            active_above_coin_min=down(extra * active),
            duration_above_coin_min=down(extra * long),
        )
        result[side] = dict(
            split=p,
            sum_odd_increases=d,
            square_extrema=[least, most],
            weighted_error_max=1 + down(UNIT * (1 - lo) / 5),
            terminal_split_min=down(UNIT * (lo + swap * (1 - lo))),
            milli=rows,
        )
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
