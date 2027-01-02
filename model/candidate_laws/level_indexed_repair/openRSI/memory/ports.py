"""Exact terminal controls, local assignments and a competing two-port experiment."""

from collections import Counter
from fractions import Fraction as F
from itertools import product


def distance(x, lo, hi):
    return max(F(0), lo - x, x - hi)


def odd_interval(errors):
    """Sharp range of the odd-parity probability with just the individual rates."""
    lo = hi = F(0)
    for p in errors:
        assert 0 <= p <= 1
        lo, hi = distance(p, lo, hi), 1 - distance(1 - p, lo, hi)
    return lo, hi


def independent_interval(errors):
    """Construct extremal couplings by splitting at most two current parity cells."""
    rates = {F(0)}
    for error in errors:
        # We only use this for a small grid, retaining all grid points attainable
        # by mixing earlier assignments with the same single-edge probabilities.
        low, high = min(rates), max(rates)
        candidates = {low, high} | {v for v in (error, 1 - error) if low <= v <= high}
        rates = {
            d + error - 2 * both
            for d in candidates
            for both in (max(0, d + error - 1), min(d, error))
        }
    return min(rates), max(rates)


def directed_errors():
    """Enumerate rational one-history response laws given the ordinary fresh bit."""
    grid = [F(i, 6) for i in range(7)]
    for c, a, b, z in product(grid, grid, grid, (0, 1)):
        # Condition on X = 1. a, b are the return rates at C = 1 and C = 0.
        y = c * a + (1 - c) * b
        miss = c * (1 - a) * z
        extra = (1 - c) * b * z
        assert c - y <= c * (1 - z) + miss
        assert y - c <= (1 - c) * (1 - z) + extra
        assert abs(y - c) <= max(c, 1 - c) * (1 - z) + miss + extra
    for errors in product(grid, repeat=4):
        assert odd_interval(errors) == independent_interval(errors)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def axes(m):
    """Rational directions along a semicircle, opposite signs at Bob."""
    left = [
        (F(m * m - i * i, m * m + i * i), F(2 * m * i, m * m + i * i))
        for i in range(m + 1)
    ]
    points = left + [(-x, y) for x, y in reversed(left)]
    result = [tuple((-1) ** j * x for x in v) for j, v in enumerate(points)]
    assert all(dot(a, a) == 1 for a in result)
    assert result[0] == result[-1] == (1, 0)
    return result


def singlet(a, b):
    """Real qubit matrices in the Z, X plane applied to the antisymmetric pair."""

    def projector(u, sign):
        z, x = (sign * c for c in u)
        return (((1 + z) / 2, x / 2), (x / 2, (1 - z) / 2))

    table = {}
    for s, t in product((-1, 1), repeat=2):
        p, q = projector(a, s), projector(b, t)
        table[s, t] = (
            p[0][0] * q[1][1]
            + p[1][1] * q[0][0]
            - p[0][1] * q[1][0]
            - p[1][0] * q[0][1]
        ) / 2
        assert table[s, t] == (1 - s * t * dot(a, b)) / 4
    assert sum(table.values()) == 1 and min(table.values()) >= 0
    return table


def local_tables(errors, paired):
    """Sample the first sign fairly and specify every subsequent sign locally."""
    count = len(errors)
    if paired:
        events = [
            (weight, (i, count - 1 - i))
            for i, weight in enumerate(errors[: count // 2])
        ]
    else:
        events = [(weight, (i,)) for i, weight in enumerate(errors)]
    rest = 1 - sum(w for w, _ in events)
    assert rest >= 0
    edges = [Counter() for _ in range(count)]
    scored = Counter()
    for weight, failures in [(rest, ()), *events]:
        for start in (-1, 1):
            sign = start
            for j, edge in enumerate(edges):
                prev = sign
                if j in failures:
                    sign = -sign
                edge[prev, sign] += weight / 2
            scored[start, sign] += weight / 2
    return edges, scored


def agree(table):
    return table.get((-1, -1), 0) + table.get((1, 1), 0)


def example(m):
    assert m >= 2
    path = axes(m)
    edges = [singlet(path[i - 1], path[i]) for i in range(1, len(path))]
    errors = [1 - agree(t) for t in edges]
    expected = [
        F(m * m, (m * m + (i - 1) ** 2) * (m * m + i**2)) for i in range(1, m + 1)
    ]
    assert errors == expected + [0] + expected[::-1]
    total = sum(errors)
    assert total < F(2, m)
    assert odd_interval(errors) == (0, total)
    # On all other branches, local alternating signs match the singlet along Z.
    opposite = singlet(path[0], path[-1])
    assert opposite == {(s, t): F(s != t, 2) for s, t in product((-1, 1), repeat=2)}
    assert agree(opposite) == 0
    weight = F(1, 4)  # X = Z = C = 1
    assert weight == F(1, 2) ** 2
    for paired in (True, False):
        controls, scored = local_tables(errors, paired)
        assert all(
            actual == Counter(target)
            for actual, target in zip(controls, edges, strict=True)
        )
        assert weight * agree(scored) == (weight if paired else weight * (1 - total))
    if m == 64:
        assert weight * total < F(1, 128)
        assert F(2449, 10000) < weight * (1 - total) < F(2450, 10000)
        print("Z = C = 1, edges", len(edges), "error sum", float(total))
        print("Local J interval", float(weight * (1 - total)), float(weight))
        print("Same controls, singlet r", agree(opposite))


if __name__ == "__main__":
    directed_errors()
    for size in (2, 3, 8, 64):
        example(size)
