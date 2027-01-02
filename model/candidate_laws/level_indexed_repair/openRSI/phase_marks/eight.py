"""Seven and eight distinct readings at arbitrary dates. See EIGHT.md."""

from fractions import Fraction as Q
from itertools import groupby, product
from math import factorial
from pathlib import Path
from runpy import run_path

PI = Q(22, 7)  # upper bound
LIMIT = {6: Q(129, 25), 7: Q(307, 50)}  # unequal gaps, units of pi
C = (730, 357, 95, 178, 358, 380, 278, 176, 96)
S = (1927, 818, 288, -31, 65, 154, 145, 43, -4)
N = 24


def table():
    """Enclose sin and cos at n/(5N) with integer Horner evaluation."""
    degree, base, scale = 280, 5 * N, 10**12
    den = factorial(degree) * base**degree
    coeff = [
        (-1) ** (k // 2) * (den // (base**k * factorial(k))) for k in range(degree + 1)
    ]
    end = 36 * 10 * N
    assert end == 72 * base
    assert 72 ** (degree + 1) * scale < factorial(degree + 1)
    values = []
    for n in range(end + 1):
        u, v, sq = coeff[-1], 0, n**2
        for k in range(degree - 2, -1, -2):
            u, v = u * sq + coeff[k], v * sq + coeff[k + 1]
        values.append((scale * u // den, scale * v * n // den))
    return scale, values


def sector():
    weights = [abs(c) + abs(s) for c, s in zip(C, S, strict=True)]
    assert 10_000 - sum(weights) > 2610
    scale, trig = table()
    rates = (5, 10, 15, 7, 12, 17, 22, 27, 32)
    cost = [[c * u + s * v for u, v in trig] for c, s in zip(C, S, strict=True)]
    least = None
    for i in range(10 * N + 1):
        base = 1000 * scale * i + N * sum(cost[k][rates[k] * i] for k in range(3))
        for j in range(i + 1):
            value = base + N * sum(cost[k][rates[k] * i + 4 * j] for k in range(3, 9))
            item = (value, i, j)
            if least is None or item < least:
                least = item
    low = Q(least[0], N * 1000 * scale)
    curvature = (
        sum(
            w * Q(r + 4 * (k >= 3), 5) ** 2
            for k, (r, w) in enumerate(zip(rates, weights, strict=True))
        )
        / 1000
    )
    assert least[1:] == (41, 0) and low > Q(2645, 1000)
    assert curvature < 51 and sum(weights) == 6123
    assert low - Q(sum(weights) * 2, 1000 * scale) - curvature / (8 * N**2) > Q(
        261, 100
    )


def cases():
    for k, limit in LIMIT.items():
        # Equal spacing, the Fourier construction, and the unequal-spacing margin.
        assert sum(Q(2 * j * k, k + 1) for j in range(k + 1)) / (k + 1) == Q(
            k**2, k + 1
        )
        assert Q(k**2, k + 1) < limit
        for w in product((0, 1), repeat=k):  # 1 marks each occurrence of l
            j = sum(w)
            if not 0 < j < k:
                continue
            runs = [len(list(g)) for b, g in groupby(w) if b]
            longest = max(runs)
            low = Q(longest, longest + 1)
            edges = [i for i in range(k - 1) if w[i] != w[i + 1]]
            two = edges[-1] - edges[0] >= 2
            pair = Q(16, 3) / PI
            if 2 * j <= k:
                assert 2 + (k - 2) * pair / 2 > limit
            elif j == k - 3:
                assert k == 7
                if two:
                    assert 4 + pair + low > limit
                else:
                    assert longest == 4 and 2 + 2 * pair + low > limit
            elif j == k - 2:
                if not two:
                    assert longest == j and 2 + pair + (k - 4) * low > limit
                elif 4 + (k - 4) * low <= limit:
                    assert k == 7 and sorted(runs) == [1, 2, 2]
                    assert any(sum(w[i : i + 4]) == 3 for i in range(k - 3))
                    high = (limit - 4) / 3
                    assert 2 / high - 1 >= Q(7, 4)
                    assert (limit - 2) / low - 4 <= Q(9, 4)
                    assert high * PI < Q(228, 100)
            else:
                assert j == k - 1 and longest >= 3
                high = (limit - 2) / (k - 2)
                assert 2 / high - 1 >= Q(7, 5)
                assert limit / low - (k - 1) <= Q(11, 5)
                assert high * PI < Q(261, 100)
                assert all(
                    any(sum(w[a : a + r + 1]) == r for a in range(k - r))
                    for r in range(6)
                )


def check():
    run_path(str(Path(__file__).with_name("six_readings.py")))["middle_gap"]()
    cases()
    sector()
    print(
        "Seven and eight readings. All 188 unequal placements and 29,161 vertices pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
