"""What can two binary detectors recover when the intervening replies are hidden?"""

from functools import cache
from math import log, sqrt

from .exact import Q, ROOT

ENVELOPE = sqrt(log(30 / 0.05) / (2 * 1024))


def cosine(c, k):
    x, y = Q(1), c
    for _ in range(abs(k)):
        x, y = y, 2 * c * y - x
    return x


def response(n):
    a = cosine(Q(-3) / 5, n)
    d = (100 - 44 * ROOT) / 240
    b = d + (1 - d) * cosine(Q(-23) / 25, n)
    return a, b, a * b


def design(t):
    return tuple(zip(*(response(n - t) for n in range(6)), strict=True))


def inner(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def solve(a, b):
    """Solve several columns together using exact elimination."""
    rows = [list(r) + list(s) for r, s in zip(a, b, strict=True)]
    size = len(rows)
    for k in range(size):
        target = next((i for i in range(k, size) if rows[i][k] != 0), None)
        if target is None:
            raise ValueError("Count distribution is ambiguous")
        rows[k], rows[target] = rows[target], rows[k]
        v = rows[k][k]
        rows[k] = [x / v for x in rows[k]]
        for j in range(size):
            if k != j:
                rows[j] = [
                    x - rows[j][k] * y for x, y in zip(rows[j], rows[k], strict=True)
                ]
    return tuple(tuple(r[size:]) for r in rows)


def inverse(rows):
    # Eliminate mass six by normalization and fit the five differences.
    b = tuple(tuple(x - row[-1] for x in row[:-1]) for row in rows)
    cols = tuple(zip(*b, strict=True))
    gram = [[inner(u, v) for v in cols] for u in cols]
    first = solve(gram, cols)
    last = tuple(-sum(v) for v in zip(*first, strict=True))
    weights = first + (last,)
    origin = tuple(row[-1] for row in rows)
    return tuple((Q(int(i == 5)) - inner(u, origin), *u) for i, u in enumerate(weights))


@cache
def estimator():
    return inverse(design(1) + design(2))


def predict(observed):
    """Six probabilities and three held moments, each with a radius multiplier."""
    if len(observed) != 6:
        raise ValueError("Supply the three sign sums for each of two appointments")
    coefs = estimator()
    held = tuple(
        tuple(inner(row, col) for col in zip(*coefs, strict=True)) for row in design(4)
    )
    return [
        (inner(weights, (Q(1), *observed)), 2 * sum(map(abs, weights[1:])))
        for weights in coefs + held
    ]


def pool(two):
    if len(two) != 2 or len(two[0]) != len(two[1]):
        raise ValueError("Two groups required")
    return [Q(x + y) / 1024 for x, y in zip(*two, strict=True)]


def estimate(block):
    rows = block["signs"]
    return predict(pool(rows[:2]) + pool(rows[2:4]))


def real(v):
    return float(v.a) + sqrt(5) * float(v.b)


def check_forecast(training, held):
    answers = pool(held["counts"][4:]) + pool(held["signs"][4:])
    result = []
    for i, ((v, e), answer) in enumerate(zip(estimate(training), answers, strict=True)):
        radius = ENVELOPE * (real(e) + (1 if i < 6 else 2))
        result.append(
            [
                round(real(v), 6),
                round(real(answer), 6),
                round(radius, 6),
                abs(real(v - answer)) > radius,
            ]
        )
    return result
