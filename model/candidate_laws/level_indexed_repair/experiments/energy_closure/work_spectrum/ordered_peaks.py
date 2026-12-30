"""Test a hydrogenic spacing on the first four maxima in each mounted scan."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
RECIPROCAL_SQUARES = [Q(1, n * n) for n in range(2, 6)]


def minimum_error(ticks):
    # For a fixed nonnegative slope, the optimal intercept is halfway
    # between the largest and smallest t_n + slope/n². Their difference
    # is piecewise linear. Its minimum occurs at a crossing or at zero.
    lines = list(zip(RECIPROCAL_SQUARES, ticks, strict=True))
    slopes = {Q(0)}
    for (x, s), (y, t) in combinations(lines, 2):
        slope = (t - s) / (x - y)
        if slope > 0:
            slopes.add(slope)
    costs = []
    for slope in slopes:
        intercepts = [t + slope * x for x, t in lines]
        lo, hi = min(intercepts), max(intercepts)
        costs.append(((hi - lo) / 2, (hi + lo) / 2, slope))
    return min(costs)


def forecast(a, b, x):
    first, second = RECIPROCAL_SQUARES[:2]
    return b + (b - a) * (second - x) / (first - second)


def check():
    read = run_path(str(HERE / "read.py"))
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(records) == {"A/4", "B/4", "A/202", "B/202"}
    for key, row in records.items():
        peaks = read["peaks"](row["lines"], "Ada")
        assert peaks == read["peaks"](row["lines"], "Bea")
        ticks = [rate * 1024 for rate, _ in peaks]
        assert all(t.denominator == 1 for t in ticks)
        a, b = ticks[:2]
        raw = [forecast(a, b, x) for x in RECIPROCAL_SQUARES[2:]]
        err, intercept, slope = minimum_error(ticks[:4])
        assert (
            max(
                abs(tick - (intercept - slope * x))
                for tick, x in zip(ticks[:4], RECIPROCAL_SQUARES, strict=True)
            )
            == err
        )
        half = Q(1, 2)
        for x, held in zip(RECIPROCAL_SQUARES[2:], ticks[2:4], strict=True):
            predictions = [
                forecast(a + da, b + db, x)
                for da, db in product((-half, half), repeat=2)
            ]
            overlap = (
                min(predictions) <= held + half and max(predictions) >= held - half
            )
            assert overlap == key.startswith("A/")
        if key.startswith("A/"):
            assert ticks[:4] == [383, 455, 479, 491] and err == Q(4, 9)
            assert raw == [Q(2401, 5), Q(61483, 125)]
        else:
            assert ticks[:4] == [466, 644, 677, 691] and err == Q(613, 42)
            assert raw == [Q(7063, 10), Q(91892, 125)]
            closest = min(ticks, key=lambda t: abs(t - raw[0]))
            assert closest == 706 and ticks.index(closest) == 6
        print(
            key,
            "consecutive maxima",
            *ticks[:4],
            "forecasts",
            *raw,
            "minimum maximum error",
            err,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
