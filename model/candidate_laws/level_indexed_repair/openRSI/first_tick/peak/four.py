"""Finite controls for the four-run bound. Uses only the standard library."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def complexity(word):
    return next(j for j in range(1, len(word) + 1) if word[j:] in word[:-1])


def incompatible(left, right):
    return not (left.startswith(right) or right.startswith(left))


def check_prefixes(m, n, ell):
    """Shortest non-repeated fourth run. Extending it keeps all mismatches."""
    a = ["0" * j + "1" * n + "0" for j in range(1, m + 1)]
    b = ["1" * j + "0" for j in range(1, n + 1)]
    c = ["0" * j + "1" * (n + 1) for j in range(ell + 1)]
    words = a + b + c
    assert len(words) == m + n + ell + 1
    assert all(incompatible(x, y) for x, y in combinations(words, 2))
    for j in range(m + 1):
        for i, suffix in enumerate(c):
            assert incompatible("0" * j + "1", suffix) == (j != i)


def device(prefix, size, gap, run_bit, exit_bit, suffix, final):
    """Denominator r+1, the clock advances through each block or repeats it."""
    r = size // gap
    den = r + 1
    rows = [[(b, i + 1, den)] for i, b in enumerate(prefix)]
    for j in range(1, size + 1):
        dest = len(rows) + 1
        bit = exit_bit if j == size else run_bit
        row = [(bit, dest, den)]
        if j % gap == 0:
            row = [(bit, dest, r), (run_bit, dest - gap, 1)]
        rows.append(row)
    for b in suffix:
        rows.append([(b, len(rows) + 1, den)])
    rows.append([(final, len(rows), den)])
    return rows


def probability(word, rows, r):
    for row in rows:
        assert sum(w for _, _, w in row) == r + 1
        assert all(0 <= j < len(rows) for _, j, _ in row)
    mass = [1] + [0] * (len(rows) - 1)
    for bit in word:
        step = [0] * len(rows)
        for i, x in enumerate(mass):
            if x:
                for b, j, w in rows[i]:
                    if b == bit:
                        step[j] += x * w
        mass = step
    return Q(sum(mass), (r + 1) ** len(word))


def clocks(m, n, ell, gap):
    """Try a clock in each of the first three runs."""
    yield "A", [], m + 1 - gap, 0, 1, [1] * (n - 1) + [0] * ell
    yield "B", [0] * m, n + 1 - gap, 1, 0, [0] * (ell - 1)
    yield "C", [0] * m + [1] * n, ell - gap, 0, 0, []


def check_scalar():
    c = Q(8, 27)
    assert 1 - Q(8, 3) * c < c and (1 - c) * Q(3, 8) < c
    assert (1 - 2 * c) / (1 - c) < 2 * c and Q(9, 16) < 2 * c
    assert Q(11, 16) ** 2 < Q(1, 2)
    assert Q(5, 6) ** 6 > Q(1, 3) > Q(9, 32)
    assert Q(2, 3) > Q(4, 5) ** 2 and Q(1, 5) ** 2 < Q(1, 12)
    for b in range(2, 41):
        for j in range(1, 40):
            x = Q(j, 20)
            # The logarithmic derivative in the later-exit calculation.
            lhs = -(b - 1) / (b - x) + (b - 2) / (2 * b + (b - 2) * x) + 1 / (2 - x)
            rhs = (b - 1) * (b - 2) * x**2 / ((b - x) * (2 * b + (b - 2) * x) * (2 - x))
            assert lhs == rhs >= 0


def check():
    check_scalar()
    counts = Counter()
    for m, n, ell in product(range(1, 13), repeat=3):
        check_prefixes(m, n, ell)
        size = m + n + ell + 1
        for s in range(1, 15):
            word = "0" * m + "1" * n + "0" * ell + "1" * s
            if s <= n:
                assert complexity(word) == n + max(m, ell)
                assert complexity(word) == max(
                    complexity(word[:-s]), complexity(word[m:])
                )
            else:
                assert complexity(word) == size
        for d in range(1, size):
            g = size - d
            r = max(1, d // g)
            if g >= 2 and r == 1:
                assert ell + 1 - g < 2 * (g - 1)
                assert n + 1 - g < 2 * (g - 1)
                if d >= 4 and g <= ell + 1:
                    assert g >= 3 and m + 2 - g < 2 * (g - 1)
            if g > 1 and m == n == ell and g <= m:
                assert d >= max(m + n, n + ell + 1)
            for tag, pre, k, run, last, post in clocks(m, n, ell, g):
                if k < r * g:
                    continue
                assert k // g == r
                rows = device(pre, k, g, run, last, post, 1)
                assert len(rows) == d
                for s in (n + 1, n + 3):
                    obs = [0] * m + [1] * n + [0] * ell + [1] * s
                    assert probability(obs, rows, r) == Q(r, r + 1) ** (r + 1)
                counts[tag] += 1
    assert set(counts) == {"A", "B", "C"}
    print("Four-run words", 12**3 * 14)
    print("Attaining clocks, two final lengths each", dict(sorted(counts.items())))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
