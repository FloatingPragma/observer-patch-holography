"""Can the other holder date a terminal reading using only the first two rates?"""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import ceil
from pathlib import Path

from . import pair_sites, pair_window

FILE = Path(__file__).with_suffix(".json")
DIGEST = "ca07aee0403e6c73738ef2d6340108f9b2895dbea922b82403d3614ef37bd74d"
N = 2**48
M = 2**40
S = 2**64
HORIZON = 257
EPS = {N: F(168, 10**9), M: F(2686, 10**9)}
STOPS = (3, 6, 11, 20, 37, 61, 103, 257)
SIZES = (M,) * 6 + (N,) * 3


def extract(source):
    raw = Path(source).read_bytes()
    assert sha256(raw).hexdigest() == pair_window.BANK
    data = json.loads(raw)
    assert data["manifest"] == pair_window.stream.PIN
    assert data["test"]["M"] == M and data["confirmation"]["earlyN"] == N
    assert tuple(data["test"]["stops"] + data["confirmation"]["stops"]) == STOPS
    return [r["homes"] + r["transfers"][1] + r["late"][1] for r in data["records"]]


def samples():
    raw = FILE.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert (
        data["manifest"] == pair_window.stream.PIN
        and data["source"] == pair_window.BANK
    )
    assert tuple(data["trials"]) == SIZES
    return data["samples"]


def intervals(first, second):
    """A table on integer visits. No input from the receiving home or its target ages."""
    p, y = F(first, N), F(second, N)
    e = EPS[N]
    assert e < p < 1 - e and e < y <= 1
    low, c, high = (
        v / (2 * u) - 1 for u, v in [(p + e, y - e), (p, y), (p - e, y + e)]
    )
    assert -F(1, 125) < low <= c <= high < F(1, 125)
    a = 2 * p / (1 - c)
    assert 0 < a < 2
    da = max(a - 2 * (p - e) / (1 - low), 2 * (p + e) / (1 - high) - a)
    # |d T_n(c)/dc| <= n / sqrt(1-c^2) on this interval. Exact amplitude <= 1.
    slope = ceil(S * F(1001, 2000) * max(c - low, high - c))
    base = ceil(S * da)
    t0, t1 = S, S * c.numerator // c.denominator
    yield (0, 0)
    for n in range(1, HORIZON + 1):
        if n <= 2:
            centre = (first if n == 1 else second) * (S // N)
            radius = ceil(S * e)
        else:
            centre = (S - t1) * a.numerator // (2 * a.denominator)
            # Each integer truncation contributes < 2 units via the sine recurrence.
            radius = base + n * (slope + 2) + 1
        yield centre - radius, centre + radius
        t0, t1 = t1, 2 * c.numerator * t1 // c.denominator - t0


def decode(table, hits, size):
    """Return every age that survives the error envelope, including possible ties."""
    assert type(hits) is int and 0 <= hits <= size
    centre = hits * (S // size)
    radius = ceil(S * EPS[size])
    return tuple(
        k
        for k, (lo, hi) in enumerate(table)
        if lo <= centre + radius and hi >= centre - radius
    )


def check(partners):
    identified = Counter()
    worst = Counter()
    aliases = Counter()
    rejected = 0
    for a, b, site in zip(
        pair_window.samples(), partners, pair_sites.cases(), strict=True
    ):
        assert a[:2] == b[:2] == site["homes"] and a[2:4] == site["charges"]
        table = list(intervals(*a[4:6]))
        decoded = [
            decode(table, hits, size) for hits, size in zip(b[2:], SIZES, strict=True)
        ]
        free, copied = decoded[:-1], decoded[-1]
        # Only now unmask B's local counts. Two resolved stops calibrate an affine map.
        before, after = free[0], free[2]
        assert len(before) == len(after) == 1
        rate = F(after[0] - before[0], STOPS[2] - STOPS[0])
        offset = before[0] - rate * STOPS[0]
        assert (rate, offset) == (1, 0)
        for n, options in zip(STOPS, free, strict=True):
            assert rate * n + offset in options
            identified[n] += int(len(options) == 1)
            worst[n] = max(worst[n], len(options))
        aliases[copied] += 1
        # In the control we use only the ordering of two stopping ages.
        rejected += int(not any(i < j for i in before for j in copied))
    return {
        "unique": dict(identified),
        "max_options": dict(worst),
        "copied_aliases": {str(k): v for k, v in aliases.items()},
        "order_rejections": rejected,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    args = parser.parse_args()
    rows = samples()
    if args.source:
        assert extract(args.source) == rows
    print(json.dumps(check(rows), sort_keys=True))
