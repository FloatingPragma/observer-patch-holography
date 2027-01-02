"""Capacity checks for one of three late questions. Run without third-party libraries."""

from fractions import Fraction as Q
from itertools import combinations, product


def check():
    # Best deterministic classical decoder with d messages. Its encoder
    # chooses the nearest triple. Shared randomness takes convex mixtures.
    inputs = [(x, y, x ^ y) for x, y in product(range(2), repeat=2)]
    table = list(product(range(2), repeat=3))

    def score(code):
        return sum(
            max(sum(a == b for a, b in zip(src, dst, strict=True)) for dst in code)
            for src in inputs
        )

    best = [max(map(score, combinations(table, d))) for d in range(1, 5)]
    assert best == [6, 9, 10, 12]

    # Trine and orthogonal flag. Each planar word has one zero.
    total = 0
    for src in inputs:
        hits = [Q(1) if bit == 0 else 1 - Q(-1, 2) ** 2 for bit in src]
        total += sum(hits)
    assert total / 12 == Q(7, 8)

    # Exact polynomial identities in the proof, checked by interpolation.
    # Degree at most two in each variable after clearing the denominator.
    grid = [Q(0), Q(1, 3), Q(1)]
    for m in grid:
        x = Q(3, 2) + m / 3
        lower = 3 * (x**2 + m**2 + (1 - x - m) ** 2)
        upper = 12 - m**2 - (3 - m) ** 2 / 2
        assert lower - upper == m * (61 * m + 24) / 6
    for s in (Q(1), Q(2), Q(3)):
        x = Q(3, 2) - s / 3
        val = x**2 + (s - 1) * x / 2 - s * (3 - s) / 2
        assert val == (16 * s**2 - 57 * s + 54) / 36
        for t, z in product(grid, repeat=2):
            poly = t**2 + (s - 1) * (1 - z) * t - s * (1 - (s - 1) * z)
            assert poly == -(1 - t) * (s + t) + (s - 1) * (s - t) * z
            assert (1 - t) * (s + t) == (t + 2 * s - 1) * (s - t) - 2 * s * (s - 1)
    assert 57**2 < 4 * 16 * 54
    return best, Q(total, 12)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
