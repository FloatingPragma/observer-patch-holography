"""Finite shuffled relay test for MATCHING.md. Run with python3 -IBS matching.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
from pathlib import Path
from runpy import run_path

four = run_path(str(Path(__file__).with_name("four.py")))
ROWS, LABELS, LISTS, MIXED = (four[k] for k in ("ROWS", "LABELS", "LISTS", "MIXED"))
boundary = four["boundary"]
SLOTS = range(4)


def scores(x, z, a, b, c):
    if b is None:
        return (0,) * 4
    first = tuple(a * c * v * t * w for v, t, w in zip(ROWS[x], b, ROWS[z]))
    return (*first, prod(first))


def read(counts, n, labels):
    """Count (setting indices x,z, Alice sign, Bob label or None, Charlie sign)."""
    if type(n) is not int or n <= 0 or labels not in LABELS:
        raise ValueError("Choose a positive batch size and a registered label set.")
    totals = [0] * 4
    attempts = successes = 0
    for (x, z, a, b, c), count in counts.items():
        if type(count) is not int or count < 0:
            raise ValueError("Attempt counts must be nonnegative integers.")
        if any(type(t) is not int or t not in SLOTS for t in (x, z)):
            raise ValueError("Setting indices must be integers from 0 through 3.")
        if any(type(t) is not int or abs(t) != 1 for t in (a, c)):
            raise ValueError("A wing must always report a sign.")
        if b is not None and (b not in labels or any(type(t) is not int for t in b)):
            raise ValueError("Unregistered success label.")
        attempts += count
        if b is not None:
            successes += count
        for i, value in enumerate(scores(x, z, a, b, c)):
            totals[i] += count * value
    if attempts != n:
        raise ValueError("Account for all preassigned attempts, including failures.")
    return F(successes, n), tuple(F(v, n) for v in totals)


def reject(counts, n, labels, epsilon, r):
    """Test a rational witness. A negative answer is inconclusive."""
    if not isinstance(epsilon, F) or epsilon <= 0 or not isinstance(r, F) or r < 0:
        raise ValueError("Use exact fractions with epsilon > 0 and r >= 0.")
    eta, h = read(counts, n, labels)
    if min(h[:3]) - 2 * epsilon < r**2 or sum(h[:3]) - h[3] - 4 * epsilon < 3 * r**2:
        return False
    if eta < 3 * r**2 or (1 + r) ** 2 > 2:
        return True
    return r >= F(1, 3) and eta < boundary(r)[1]


def widths(rows):
    """Eight times D_X, omitting terms constant over Alice's current choice."""
    sums = [sum(row) for row in rows]
    values = [[4 * t + s for s, t in zip(sums, col)] for col in zip(*rows)]
    assert all(sum(v) == 4 * sum(col) + sum(sums) for v, col in zip(values, zip(*rows)))
    return max(max(v) - min(v) for v in values)


def memory():
    """Both martingale widths on every pair of possible local histories."""
    for a, c, b in product(LISTS, LISTS, LABELS[0]):
        matrices = [[[] for _ in SLOTS] for _ in SLOTS]
        for x, z in product(SLOTS, repeat=2):
            y = scores(x, z, a[x], b, c[z])
            ell = sum(y[:3]) - y[3]
            assert abs(ell) == 2
            for matrix, value in zip(matrices, (*y[:3], ell // 2)):
                matrix[x].append(value)
        for matrix in matrices:
            assert widths(matrix) ** 2 + widths(list(zip(*matrix))) ** 2 <= 288


def capacities(i, j):
    """Four times each pairing function, using the five possible types."""

    def size(t, axis):
        return 1 if t == MIXED else 2 * (axis == t)

    match = 4 * (i == j != MIXED)
    return (
        *(size(i, k) * size(j, k) for k in range(3)),
        match,
        match + 2 * (MIXED in (i, j)),
    )


def pairing():
    types = range(5)
    for a, b, c, d in product(types, repeat=4):
        terms = capacities(a, c), capacities(b, d), capacities(a, d), capacities(b, c)
        for (x, y, z, w), limit in zip(zip(*terms), (4, 4, 4, 8, 8)):
            assert abs(x + y - z - w) <= limit
    expected = [
        sum(v) for v in zip(*(capacities(i, j) for i, j in product(types, repeat=2)))
    ]
    totals = Counter()
    for perm in permutations(types):
        for i, j in enumerate(perm):
            totals.update(dict(enumerate(capacities(i, j))))
    assert all(totals[i] == 24 * v for i, v in enumerate(expected))
    # Aligned cycling matches every coordinate. Hidden pairing averages one third.
    assert all(capacities(i, i)[3] == 4 for i in range(3))
    assert (
        sum(sum(i == j for i, j in enumerate(p)) for p in permutations(range(3))) == 6
    )


def example(n, labels, eta, visibility):
    """Integral counts from an ideal table. These are not detector data."""
    counts = {}
    for x, z, a, c in product(SLOTS, SLOTS, (-1, 1), (-1, 1)):
        counts[x, z, a, None, c] = n * (1 - eta) / 64
        for b in labels:
            v = sum(scores(x, z, a, b, c)[:3])
            counts[x, z, a, b, c] = (
                n * eta * (1 + visibility * v / 3) / (64 * len(labels))
            )
    assert all(t >= 0 and t.denominator == 1 for t in counts.values())
    return {k: int(t) for k, t in counts.items()}


def check():
    memory()
    pairing()
    n, eps, r = 1_536_000, F(3, 1000), F(89, 250)
    exponent = n * eps**2 / 2
    term = partial = F(1)
    for i in range(1, 26):
        term *= exponent / i
        partial += term
    assert exponent == F("6.912") and partial > 1000
    assert boundary(r)[1] > F("0.5207")
    for labels in LABELS:
        counts = example(n, labels, F(1, 2), F(4, 5))
        assert read(counts, n, labels) == (F(1, 2), (F(2, 15),) * 3 + (0,))
        assert reject(counts, n, labels, eps, r)
        if len(labels) == 4:
            assert set(counts.values()) == {600, 2200, 3800, 5400, 12000}
        classical = example(3 * n, labels, F(1, 3), F(1))
        assert not reject(classical, 3 * n, labels, eps, F(1, 3))
        assert not reject(classical, 3 * n, labels, eps, F(3, 10))
        incomplete = {k: v for k, v in counts.items() if k[3] is not None}
        try:
            read(incomplete, n, labels)
        except ValueError as exc:
            assert "failures" in str(exc)
        else:
            raise AssertionError("Dropped attempts accepted.")
    print(
        "Memory and pairing bounds verified. Synthetic example rejects at risk < 0.009."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
