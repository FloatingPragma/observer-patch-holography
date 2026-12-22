"""Measure total settled work from ready marks alone and test what the price omits."""

import gzip
from hashlib import sha256
import json
from math import exp, fsum, log
from pathlib import Path

from scipy.stats import binom

from . import forecast
from model.candidate_laws.duet.experiments.duet_paid import read

BASE = Path(__file__).parent


def integer_interval(k, n):
    """Direct binomial tails for all nonnegative half-unit prices without a menu."""
    if not 0 <= k <= n or n <= 0:
        raise ValueError("Invalid clock count")
    tail = 0.01 / (2 * 160)

    def first_true(condition):
        hi = 1
        while not condition(hi):
            hi *= 2
        lo = 0
        while lo < hi:
            mid = (lo + hi) // 2
            if condition(mid):
                hi = mid
            else:
                lo = mid + 1
        return lo

    def p(d):
        return forecast.P0 * exp(-d / 64)

    low = first_true(lambda d: binom.cdf(k, n, p(d)) >= tail)
    high = first_true(lambda d: binom.sf(k - 1, n, p(d)) < tail) - 1 if k else None
    return [low, high]


def weigh(surveys):
    """No known post menu, sources, prices, modes or capture outcomes."""
    hits, n = forecast.counts(surveys)
    intervals = [integer_interval(k, n) for k in hits]
    if any(b is not None and b < a for a, b in intervals):
        raise ValueError("A local reading excludes every integer price")
    least = sum(a for a, b in intervals)
    most = (
        None if any(b is None for a, b in intervals) else sum(b for a, b in intervals)
    )
    continuous = (
        -64 * fsum(log(k / (n * forecast.P0)) for k in hits) if min(hits) else None
    )
    return dict(halves=[least, most], continuous=continuous)


def report():
    raw = gzip.decompress((BASE / "records.json.gz").read_bytes())
    rows = json.loads(raw)
    readings = [
        weigh([shot[0] for _, shots in groups for shot in shots])
        for _, _, groups in rows
    ]
    for reading, (name, prep, _) in zip(readings, rows, strict=True):
        # The opening check uses only initial payments and load costs, without a clock.
        opening = (
            sum(prep["start"]) - 120 + (4 if name in ("AA", "AB", "BA", "BB") else 0)
        )
        free, written, _ = forecast.opening(name, prep)
        assert opening == int(sum(free + written)) + 1
        lo, hi = reading["halves"]

        def permits(k):
            return lo <= k and (hi is None or k <= hi)

        reading.update(
            setting=name,
            including_signal=opening,
            permits_settled=permits(opening - 1),
            permits_all=permits(opening),
        )
    return dict(sha256=sha256(raw).hexdigest(), readings=readings)


def main():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    result = report()
    path = BASE / "weight.json"
    if path.exists():
        read.compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    for item in result["readings"]:
        print(item)


if __name__ == "__main__":
    main()
