"""Exact controls for the first-tick comparison with intersecting cycles."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


def bound(d, n):
    q = (n - 1) // d
    return Q(q**q, (q + 1) ** (q + 1)) if q else Q(1)


def tick_mass(kernel, den, limit):
    """Integer numerators for the first 1, with one entry per starting state."""
    values = [den - sum(row) for row in kernel]
    assert all(x >= 0 for x in values)
    for _ in range(limit):
        yield values
        values = [
            sum(w * v for w, v in zip(row, values, strict=True)) for row in kernel
        ]


def verify_clocks():
    cases = 0
    for d in range(1, 13):
        for q in range(8):
            rows = [[0] * d for _ in range(d)]
            for i in range(d - 1):
                rows[i][i + 1] = q + 1
            rows[-1][0] = q
            for n, mass in enumerate(tick_mass(rows, q + 1, (q + 1) * d), 1):
                if n > q * d:
                    start = d - (n - q * d)
                    assert Q(mass[start], (q + 1) ** n) == bound(d, n)
                    cases += 1
    return cases


def cycle_sets(kernel):
    """Vertex sets of all directed simple cycles on a tiny test graph."""
    d = len(kernel)
    return {
        frozenset(c)
        for k in range(1, d + 1)
        for c in permutations(range(d), k)
        if all(kernel[c[j - 1]][c[j]] for j in range(k))
    }


def classify(kernel):
    cycles = cycle_sets(kernel)
    edges = [(a, b) for a, b in combinations(cycles, 2) if not a & b]
    if not edges:
        return 1
    d = len(kernel)
    for flags in product((0, 1), repeat=d):
        if any(len({flags[x] for x in c}) != 1 for c in cycles):
            continue
        if all(flags[min(a)] != flags[min(b)] for a, b in edges):
            return 2
    return 0


def verify_graphs():
    counts = Counter()
    # The bidirectional triangle has no vertex common to all cycles.
    tri = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
    assert classify(tri) == 1 and not set.intersection(*map(set, cycle_sets(tri)))
    assert classify([[1, 1], [0, 1]]) == 2
    assert classify([[1, 1], [1, 1]]) == 0
    for bits in product((0, 1), repeat=9):
        rows = [bits[i : i + 3] for i in (0, 3, 6)]
        case = classify(rows)
        counts[case] += 1
        if not case:
            continue
        for n, mass in enumerate(tick_mass(rows, 4, 15), 1):
            if case == 1:
                assert Q(max(mass), 4**n) <= bound(3, n)
            elif n > 6:
                assert Q(max(mass), 4**n) <= Q(4, 27)
    return counts


def verify_counts():
    for p, r in product((Q(i, 30) for i in range(31)), repeat=2):
        for numerator in (r**2 + p**3, r**2 + p**2 * r + p**4):
            assert (1 - p) * (1 - r) * numerator <= Q(4, 27)
    # If two jumps of the second list suffice, enumerate all alternatives
    # on short first lists. Four first-list entries suffice to test the cut.
    for a, b in product(range(1, 7), repeat=2):
        for x, y in product(range(1, b + 1), repeat=2):
            if x + y <= a + b:
                continue
            for steps in product(range(1, a + 1), repeat=4):
                sums = [sum(steps[:i]) for i in range(5)]
                if y in sums:
                    assert sums.index(y) >= 2
                    if x + y in sums:
                        assert sums.index(x + y) >= 4
                elif x + y in sums:
                    assert sums.index(x + y) >= 3


def verify_many():
    def count_bound(r, j):
        return comb(r + j - 1, j) * Q(r**r * j**j, (r + j) ** (r + j))

    assert Q(8**8, factorial(8)) * Q(10, 27) ** 8 < Q(4, 27)
    assert count_bound(4, 4) == Q(35, 256)
    for r in range(2, 41):
        prev = Q(1)
        for q in range(2, 21):
            j = (q - 1) * r + 1
            ratio = count_bound(r, j) * Q((q + 1) ** (q + 1), q**q)
            assert 0 < ratio < prev
            prev = ratio
    for d in range(1, 21):
        for n in range(2 * d + 1, 7 * d + 1):
            for size in range(1, d + 1):
                r = d // size
                z = (d - n) % size
                j = (n - d + z) // size
                candidate = count_bound(r, j)
                assert candidate <= bound(d, n)
                if size == d:
                    assert candidate == bound(d, n)
    print("Many-family and equal-block comparisons passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Attaining clocks", verify_clocks())
    print("Three-state supports by family count (0 outside)", dict(verify_graphs()))
    verify_many()
    verify_counts()
    print("Two-list length and probability controls passed")
