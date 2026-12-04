"""Exact interval exclusion for observer 1597170305's two-threshold reading."""

from fractions import Fraction as Q
from math import comb

from .tomography import circuit, polynomial_rows


def receiver_polynomials(archive, count):
    gram, heads, inputs = circuit(archive)
    column = inputs[:, 0]
    moments = []
    for _ in range(count):
        moments.append(int(heads[1] @ column))
        column = gram @ column
    # Undo the 9**t scaling in P_t(K/9) to recover P_t(h**2 K).
    return [[m * (c // 9**(t-k)) for k, (m, c) in enumerate(zip(moments, row))]
            for t, row in enumerate(polynomial_rows(count - 1))]


def bernstein(coefficients, low, high):
    """Coefficients in the Bernstein basis on [low, high]."""
    degree = len(coefficients) - 1
    powers = [
        (high - low)**k * sum(coefficients[m] * comb(m, k) * low**(m-k)
                              for m in range(k, degree + 1))
        for k in range(degree + 1)
    ]
    return [sum(powers[k] * Q(comb(i, k), comb(degree, k)) for k in range(i + 1))
            for i in range(degree + 1)]


def bisect_coefficients(row):
    left, right = [row[0]], [row[-1]]
    while len(row) > 1:
        row = [(x + y) / 2 for x, y in zip(row, row[1:])]
        left.append(row[0])
        right.append(row[-1])
    return left, right[::-1]


def excluded(rows, compatible_pairs, ratio):
    # Bernstein weights are nonnegative and sum to one on the interval.
    # Bound the absolute signal before deciding whether a new maximum can occur.
    levels, previous = [], []
    greatest_lower = Q(0)
    for row in rows:
        low, high = min(row), max(row)
        previous.append(greatest_lower)
        levels.append(max(-low, high))
        greatest_lower = max(greatest_lower, low, -high)
    for start, stop in compatible_pairs:
        if levels[start] <= previous[start] or levels[stop] <= previous[stop]:
            continue
        if levels[stop] > ratio * previous[start]:
            return False
    return True


def continuous_control(archive, candidate_pairs, ordinary, changed):
    """Prove the measured rise impossible throughout the closed gain interval."""
    polynomials = receiver_polynomials(archive, len(ordinary))
    for gain, native in ((Q(1, 3), ordinary), (Q(1, 2), changed)):
        if any(sum(c * gain**(2*k) for k, c in enumerate(row)) != sample
               for row, sample in zip(polynomials, native, strict=True)):
            raise ValueError("Gain polynomial differs from a native optical reading")
    low, high = Q(9, 20), Q(1, 2)
    # Subdivide h**2. All rational endpoints, including shared boundaries,
    # belong to the certificate. Stop as soon as the whole panel is excluded.
    pending = [([bernstein(row, low**2, high**2) for row in polynomials], 0)]
    panels = 0
    max_depth = 0
    while pending:
        rows, depth = pending.pop()
        if excluded(rows, candidate_pairs, 10):
            panels += 1
            max_depth = max(max_depth, depth)
            continue
        if depth == 12:
            raise ValueError("Gain interval not certified")
        lower, upper = zip(*(bisect_coefficients(row) for row in rows))
        pending.extend(((lower, depth + 1), (upper, depth + 1)))
    return {"excluded_closed_gain_interval": [str(low), str(high)],
            "threshold_ratio_at_least": 10, "certified_panels": panels, "max_depth": max_depth}
