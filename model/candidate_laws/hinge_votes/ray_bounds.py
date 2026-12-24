"""Bounds from six sets of four readings. No address, chart or launch timestamp."""

from itertools import combinations
from fractions import Fraction


def bounds(readings, *, all_pairs=False):
    """Row order +A,-A,+B,-B,+C,-C. Columns O,A,B,C."""
    if len(readings) != 6 or any(len(row) != 4 for row in readings):
        raise ValueError("Require six launches and four stations")
    forward = readings[::2]
    reverse = readings[1::2]
    upper = []
    for i, (p, m) in enumerate(zip(forward, reverse, strict=True), 1):
        if None in (p[0], p[i], m[i], m[0]):
            raise ValueError("Missing arm endpoint")
        upper.append(Fraction(p[0] - p[i] + m[i] - m[0]) / 2)
    lower = {}
    for i, j in combinations(range(3), 2):
        if all_pairs:
            differences = [
                row[j + 1] - row[i + 1]
                for row in readings
                if None not in (row[j + 1], row[i + 1])
            ]
            if len(differences) < 2:
                raise ValueError("No second launch")
            value = max(differences) - min(differences)
        else:
            p, q = forward[i], forward[j]
            if None in (p[j + 1], p[i + 1], q[i + 1], q[j + 1]):
                raise ValueError("Missing alarm")
            value = p[j + 1] - p[i + 1] + q[i + 1] - q[j + 1]
        lower[i, j] = max(0, Fraction(value) / 2)
    return upper, lower


def margin(upper, lower, reading_error=0):
    """Positive excludes every Euclidean dimension, including after this much error."""
    if reading_error < 0:
        raise ValueError("Negative tolerance")
    slack = 2 * reading_error
    return sum(max(0, x - slack) ** 2 for x in lower.values()) - 3 * sum(
        (x + slack) ** 2 for x in upper
    )


def saturated(readings):
    """These order and equality conditions suffice for any fixed increasing clocks."""
    upper, lower = bounds(readings)
    if min(upper) <= 0:
        return False
    forward = readings[::2]
    for i, (p, m) in enumerate(zip(forward, readings[1::2], strict=True), 1):
        if p[0] != m[0] or m[i] <= p[i]:
            return False
        if any(other[i] != m[i] for j, other in enumerate(forward, 1) if j != i):
            return False
    return all(lower[i, j] == upper[i] + upper[j] for i, j in lower)
