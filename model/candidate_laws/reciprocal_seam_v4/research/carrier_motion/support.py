"""Integer certificate for the two-tag release on Level 2. No numerical libraries."""

import json
from fractions import Fraction as F
from itertools import permutations
from math import factorial

SCALE = 10**15
RATE = F(3141592653589793, 4 * SCALE)
DEN = 108 * RATE.denominator
G = int(DEN * RATE)
N = 20
PAIRS = list(permutations(range(5), 2))


def budget():
    # pi/4 = 4 atan(1/5) - atan(1/239). Alternating upper and lower sums.
    def atan(d, n):
        return sum(F((-1) ** k, (2 * k + 1) * d ** (2 * k + 1)) for k in range(n))

    lo = 4 * atan(5, 16) - atan(239, 5)
    hi = 4 * atan(5, 17) - atan(239, 6)
    assert RATE - F(1, SCALE) < lo < hi < RATE + F(1, SCALE)
    assert 2 * RATE + F(36, 108) < 2
    # Unitary error on the actual input, plus Taylor's integral
    # remainder and at most forty independent half-grid roundings.
    per = (F(2, SCALE) + F(2 ** (N + 1), factorial(N + 1))) * F(10001, 10000) + F(
        4, SCALE
    )
    assert per < F(5, 10**14)
    assert 19 * per < F(1, 10**12)
    assert (2 + F(1, 10**12)) * 19 * per < F(3, 10**12)
    return F(3, 10**12)


def advance(v, cost, swap):
    # Compute the degree-N Taylor sum in exact Gaussian integers.
    # At order k the common denominator (besides SCALE) is k! DEN^k.
    assert len(v) == len(cost) == len(swap) <= 20
    assert sum(a * a + b * b for a, b in v) * 10000**2 <= (10001 * SCALE) ** 2
    assert all(j >= 0 and swap[j] == i for i, j in enumerate(swap))
    assert all(0 <= e <= 36 for e in cost)
    h = [e * RATE.denominator for e in cost]
    term = total = v
    den = 1
    for k in range(1, N + 1):
        step = []
        for (a, b), j, e in zip(term, swap, h, strict=True):
            x, y = term[j]
            step.append((e * b + G * (b - y), -e * a - G * (a - x)))
        term = step
        factor = DEN * k
        total = [
            (a * factor + x, b * factor + y)
            for (a, b), (x, y) in zip(total, term, strict=True)
        ]
        den *= factor
    return [((a + den // 2) // den, (b + den // 2) // den) for a, b in total]


def numerators(v):
    return [a * a + b * b for a, b in v]


def run():
    err = budget()
    cost = [
        sum((int(i <= k) - 3 * int(j <= k)) ** 2 for k in range(4)) for i, j in PAIRS
    ]
    v = [(SCALE if pair == (0, 4) else 0, 0) for pair in PAIRS]
    for t in range(19):
        k = 3 - t % 4
        moves = list(range(5))
        moves[k], moves[k + 1] = moves[k + 1], moves[k]
        v = advance(v, cost, [PAIRS.index((moves[i], moves[j])) for i, j in PAIRS])
    terminal = numerators(v)
    assert F(min(terminal), SCALE**2) - err > F(1175331, 10**8)
    isolated = [
        numerators(advance([(SCALE, 0), (0, 0)], [1, e], [1, 0]))[1] for e in (4, 9)
    ]
    p, q = (F(n, SCALE**2) for n in isolated)
    assert 0 < p - err and p + err < F(1, 2) and q - err > F(499, 1000)
    return {
        "guide": [152, 288, 291, 290, 153],
        "terminal_write": 19,
        "pair_indices": [list(pair) for pair in PAIRS],
        "common_denominator": str(SCALE**2),
        "absolute_error_at_most": str(err),
        "terminal_numerators": [str(n) for n in terminal],
        "isolated_numerators": [str(n) for n in isolated],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
