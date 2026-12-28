"""Exact spectral and counting certificates for simultaneous collections."""
from fractions import Fraction as F
import json
from pathlib import Path

from . import reader


def positive(matrix):
    """Check all leading principal minors by fraction-free elimination."""
    prev = 1
    for k, row in enumerate(matrix):
        pivot = row[k]
        if pivot <= 0:
            return False
        for other in matrix[k+1:]:
            for j in range(k+1, len(row)):
                other[j], rem = divmod(pivot*other[j]-other[k]*row[j], prev)
                if rem:
                    raise ArithmeticError("Inexact principal minor")
        prev = pivot
    return True


def spectral(chart, bound):
    """Certify that the averaging matrix contracts centred vectors by less than bound."""
    n = len(chart)
    p, q = bound.numerator, bound.denominator
    if not all(len(set(row)) == len(row) == 3 and all(i in chart[j] for j in row)
               for i, row in enumerate(chart)):
        raise ValueError("Expected three reciprocal links")
    for sign in (-1, 1):
        scaled = [[3*n*p*(i == j) + sign*q*(n*(j in row)-3) for j in range(n)]
                  for i, row in enumerate(chart)]
        if not positive(scaled):
            return False
    return True


def matchings(allowed):
    """Partition a regular relation into disjoint permutations, and verify coverage."""
    pending = [set(row) for row in allowed]
    n = len(allowed)
    result = []
    while any(pending):
        source = {}

        def insert(i, tried):
            for j in sorted(pending[i]-tried):
                if j in tried:
                    continue
                tried.add(j)
                if j not in source or insert(source[j], tried):
                    source[j] = i
                    return True
            return False

        for i in range(n):
            if not insert(i, set()):
                raise ValueError("No matching")
        pairs = sorted((i, j) for j, i in source.items())
        if [i for i, _ in pairs] != list(range(n)) or set(source) != set(range(n)):
            raise ValueError("Not a permutation")
        for i, j in pairs:
            pending[i].remove(j)
        result.append(pairs)
    return result


def forced(chart):
    if not __debug__:
        raise RuntimeError("Enable certificate checks")
    bound = F(1879, 2000)
    assert 8*bound**3-6*bound-1 < 0 and bound > F(1, 2)
    assert spectral(chart, bound)
    logs = reader.first_arrivals(chart)
    assert len(chart) == 80 and all(len(row) == 12 for row in logs)
    counts = {}
    for lag in (9, 10):
        absent = [set().union(*row[lag+1:]) for row in logs]
        permutations = matchings(absent)
        assert len(permutations) == {9: 4, 10: 1}[lag]
        assert all(j in absent[i] for pairs in permutations for i, j in pairs)
        counts[lag] = len(permutations)*(12-lag)
    return counts


if __name__ == "__main__":
    for row in Path(__file__).with_name("results.jsonl").read_text().splitlines():
        chart = json.loads(row)["chart"]
        if len(chart) == 80:
            print(forced(chart))
