"""Bound the common-phase-insensitive statistic from Ada's and Bea's own books."""

from fractions import Fraction as F
import gzip
import json
from math import isqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parents[3] / "joint/spectroscopy/read.py"))["READER"]
GAIN = 2**20
EPS = 2 * (F(1, 2 * GAIN) + F(5, 10**8))


def measure(book, observer):
    codes = reader["decode"](book["books"][observer])
    dates = reader["clock"](book["books"][observer])["read"]
    assert len(codes) == len(dates) == 6
    assert all(a < b for a, b in zip(dates, dates[1:]))
    assert codes[:2] == [GAIN, 0]
    x, y, a, b = (F(code, GAIN) for code in codes[2:])
    norm2 = x * x + y * y
    low = F(isqrt(norm2.numerator * 10**24 // norm2.denominator), 10**12)
    high = low + F(1, 10**12)
    assert low**2 <= norm2 <= high**2 and low > EPS
    projected = (a * (x * x - y * y) + 2 * b * x * y) / norm2
    # The centered estimate uses observed norm and observed squared unit direction.
    error = 2 * EPS + 4 * EPS / low
    return (low - projected - error, high - projected + error), (x, y), dates[-1]


def score(books, observer):
    data = {name: measure(book, observer) for name, book in books.items()}
    expected = {
        "off": 0,
        "positive": 0,
        "negative": 0,
        "balanced": 1,
        "common": 0,
        "balanced common": 1,
    }
    assert set(data) == set(expected)
    for name, (bounds, _, _) in data.items():
        target = expected[name]
        assert (
            target - F(1, 75000)
            < bounds[0]
            <= target
            <= bounds[1]
            < target + F(1, 75000)
        )
    for name, held in (("off", "common"), ("balanced", "balanced common")):
        p, q = data[name][1], data[held][1]
        assert sum((x - y) ** 2 for x, y in zip(p, q)) > F(9, 100)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    books = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    a, b = (score(books, observer) for observer in ("Ada", "Bea"))
    for key in ("off", "positive", "negative", "balanced", "common", "balanced common"):
        assert a[key][:2] == b[key][:2]
        low, high = a[key][0]
        print(key, f"{float(low):.9f} .. {float(high):.9f}")
    print(
        "Final reporting credits",
        a["off"][2],
        b["off"][2],
        "; total paid",
        sum(r["paid"] for r in books.values()),
    )
