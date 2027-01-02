"""Exact clock bounds for nine and ten distinct answers at arbitrary dates."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import groupby
from math import factorial

# m, span, ratio limits and cost in thousandths, then cos/sin in 1/10000.
SECTORS = (
    (
        2,
        3,
        1600,
        2200,
        720,
        [9043, 3050, 2996, 4675, 3287, 1727],
        [17547, 4798, 1388, 2323, 1620, 74],
    ),
    (
        2,
        4,
        1500,
        2400,
        780,
        [8106, 2456, 3025, 4297, 3330, 2281, 1468],
        [18524, 5907, 349, 2916, 2149, 344, -301],
    ),
    (
        3,
        3,
        1425,
        1910,
        821,
        [8187, 3303, 602, 2679, 4942, 4351, 1970],
        [19812, 8275, 2556, -1313, -264, 733, 456],
    ),
    (
        4,
        7,
        1280,
        2130,
        872,
        [5952, 3660, 1548, 338, 1053, 2356, 3294, 3214, 2418, 1813, 1264, 681],
        [19493, 8710, 4282, 1604, 36, 470, 1064, 1275, 1245, 534, 117, -86],
    ),
)

N = 64
SCALE = 10**12
DEGREE = 320
BASE = 1000 * N
DEN = BASE**DEGREE * factorial(DEGREE)
COEFF = tuple(
    (-1) ** (k // 2) * (DEN // (BASE**k * factorial(k))) for k in range(DEGREE + 1)
)


@lru_cache(None)
def trig(n):
    """Integer Taylor polynomials at n/BASE, then round down."""
    assert 0 <= n <= 92 * BASE
    c, s, q = COEFF[-1], 0, n**2
    for k in range(DEGREE - 2, -1, -2):
        c, s = c * q + COEFF[k], s * q + COEFF[k + 1]
    return c * SCALE // DEN, s * n * SCALE // DEN


def certificate(m, span, a, b, c, cc, ss):
    assert 92 ** (DEGREE + 1) * SCALE < factorial(DEGREE + 1)
    assert 1 <= m and 1 <= span and 1000 < a < b
    assert len(cc) == len(ss) == m + span + 1
    weights = [abs(i) + abs(j) for i, j in zip(cc, ss, strict=True)]
    rates = [1000 * i for i in range(1, m + 1)] + [
        a + 1000 * i for i in range(span + 1)
    ]
    upper = [r + (b - a if k >= m else 0) for k, r in enumerate(rates)]
    assert max(upper) <= 9200
    assert sum(weights) < 70000
    # Precompute the rotation shared by all shifted frequencies.
    rotations = [trig((b - a) * j) for j in range(10 * N + 1)]
    least = None
    for i in range(10 * N + 1):
        fixed = 10000 * i * SCALE
        u = v = 0
        for k, r in enumerate(rates):
            co, si = trig(r * i)
            x = co * cc[k] + si * ss[k]
            if k < m:
                fixed += N * x
            else:
                u += x
                v += co * ss[k] - si * cc[k]
        value = fixed * SCALE + N * min(u * p + v * q for p, q in rotations[: i + 1])
        if least is None or value < least:
            least = value
    low = Q(least, 10000 * N * SCALE**2)
    curvature = Q(sum(w * r * r for w, r in zip(weights, upper, strict=True)), 10**10)
    lower = low - curvature / (8 * N**2) - Q(70, SCALE)
    assert low > Q(
        {(2, 3): 2477, (2, 4): 2495, (3, 3): 2602, (4, 7): 2758}[m, span], 1000
    )
    assert curvature < 80
    assert lower > Q(c, 1000) * Q(22, 7)


def patterns(length, word=(0,)):
    if len(word) == length:
        if max(word):
            yield (word[0],) + word + (word[-1],)
        return
    for label in range(max(word) + 2):
        yield from patterns(length, word + (label,))


def adjoining(word, i, label):
    count = 0
    for step in (-1, 1):
        k = i + step
        while 0 <= k < len(word) and word[k] == label:
            count += 1
            k += step
    return count


def exclude(word, label, m, others, start, end, limit, depth=0):
    """Return a count of certified subintervals. Fail if any remains unresolved."""
    low = {label: start}
    for h, (run, adj) in others.items():
        value = max(start, Q(56, 33) - end, Q(run, run + 1))
        if adj:
            value = max(value, 2 - end)
        if run >= 2 and m >= 2:
            value = max(value, min(2 - end, 11 * start / 9))
        for r, s, a, b, c, _, _ in SECTORS:
            if m >= r and adj >= s and end * 1000 <= c and value * 1000 >= a * end:
                value = max(value, b * start / 1000)
        low[h] = value

    # Maximal sum for a tiling by single places and unequal adjacent pairs.
    prev, total = 0, low[word[0]]
    for i, h in enumerate(word[1:], 1):
        prev, total = total, max(total + low[h], prev + 2 if h != word[i - 1] else 0)
    if total > limit:
        return 1
    assert depth < 16, (word, label, start, end)
    mid = (start + end) / 2
    return exclude(word, label, m, others, start, mid, limit, depth + 1) + exclude(
        word, label, m, others, mid, end, limit, depth + 1
    )


def placements(k):
    target = Q(k**2, k + 1)
    limit = target + Q(1, 1000)
    assert 2 + Q((k - 2) ** 2, k - 1) > limit
    assert sum(Q(2 * j * k, k + 1) for j in range(k + 1)) / (k + 1) == target
    cases = parts = segments = 0
    for word in patterns(k - 2):
        parts += 1
        runs = {i: 0 for i in set(word)}
        for h, g in groupby(word):
            runs[h] = max(runs[h], len(list(g)))
        for label, m in runs.items():
            others = {
                h: (
                    run,
                    max(
                        adjoining(word, i, label) for i, z in enumerate(word) if h == z
                    ),
                )
                for h, run in runs.items()
                if h != label
            }
            cases += 1
            segments += exclude(word, label, m, others, Q(m, m + 1), limit / k, limit)
    assert parts == {8: 202, 9: 876}[k]
    assert (cases, segments) == {8: (673, 739), 9: (3262, 3568)}[k]
    print(
        k + 1,
        "readings,",
        cases,
        "assignments,",
        segments,
        "rational intervals verified.",
    )


def check():
    for k in (8, 9):
        placements(k)
    for data in SECTORS:
        certificate(*data)
    print("Four sectors, 205761 vertices each. Sharp costs 64/9 and 81/10.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
