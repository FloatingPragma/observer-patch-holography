"""Minimum number of recovered charges for a prescribed message threshold."""

from fractions import Fraction as Q
import json
from math import comb

from . import estimate, measure

P = Q("1.6309682414") / 4
N = estimate.N


def count(r, limit):
    """Distinct length-r prefixes extendible to a fixed remaining inventory."""
    a, b, c = limit
    return sum(
        comb(r, i)
        * sum(comb(r - i, j) for j in range(max(0, r - i - c), min(b, r - i) + 1))
        for i in range(max(0, r - b - c), min(a, r) + 1)
    )


def growth(x, terms):
    # Positive odd expansion for log(x) with geometric tail.
    assert x >= 1
    q = Q(x - 1, x + 1)
    base = 2 * sum(q**k / k for k in range(1, 2 * terms, 2))
    return base, base + 2 * q ** (2 * terms + 1) / ((2 * terms + 1) * (1 - q * q))


def log_interval(m):
    n = m.bit_length() - 1
    return tuple(
        n * a + b for a, b in zip(growth(2, 12), growth(Q(m, 2**n), 12), strict=True)
    )


def small(data):
    limit = list(data["inventory"].values())
    threshold = P * data["owners"]
    assert count(sum(limit), limit) == int(data["messages"])
    lo, hi = 0, sum(limit)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        a, b = log_interval(count(mid, limit))
        if b < threshold:
            lo = mid
        else:
            assert a > threshold
            hi = mid
    values = [count(i, limit) for i in (lo, hi)]
    assert log_interval(values[0])[1] < threshold < log_interval(values[1])[0]
    return dict(first_crossing=hi, counts_before_and_at=[str(x) for x in values])


def sphere():
    a, b = growth(3, 230)
    r = N * P // b + 1
    assert (r - 1) * b < N * P and r * a - N * P > Q(1, 2)
    assert 1000 * r < 372 * N
    # Each count has mean >= .651 N/5. Concentration of original singles
    # is inherited from the component proof, after conditioning on offers.
    assert 2 * Q(651, 1000) * (Q(1, 5) - Q(125, 651)) ** 2 * N > 400
    # Erase all strings with an occupancy above N/8. Uniform ternary
    # weights here are solely a way of counting strings.
    assert 2 * (Q(N, 8) - Q(r, 3)) ** 2 / r > 400
    assert 3 * Q(10, 27) ** 400 < Q(1, 10)
    assert (1 + Q(1, 2)) * Q(9, 10) > 1
    return dict(
        first_crossing=str(r),
        fraction=float(Q(r, N)),
        log_threshold_per_owner=str(P),
        minimum_margin_in_log_three_bound="1/2",
    )


def result():
    receipt = json.loads(measure.SCAN.read_text())["comparison"]
    for row in receipt.values():
        assert row["readers"][0] not in row["original_singles"]
    return dict(
        regions={name: small(row) for name, row in receipt.items()}, full=sphere()
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable the assertion checks")
    print(json.dumps(result(), indent=2))
