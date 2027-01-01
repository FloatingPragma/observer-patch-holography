"""Finite checks for the two extension arguments in PC-91725."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


def distance(x, y):
    return sum(a != b for a, b in zip(x, y, strict=True))


def spare_label(n, k):
    """Recover all overlap ratios from queries on distinct labels only."""
    labels = tuple(range(n))
    f = labels[:k]
    # Include a zero on some old labels. Only unused-label entries must be live.
    rows = [
        [1 if i == j else (i + j) % 3 - 1 if j < k else 2 + i + j for j in labels]
        for i in range(k)
    ]

    def value(word):
        return prod(rows[i][j] for i, j in enumerate(word))

    data = {g: value(g) for g in permutations(labels, k)}
    assert data[f] == 1
    for i in range(k):
        for j in labels:
            g = list(f)
            g[i] = j
            if j >= k or i == j:
                recovered = data[tuple(g)]
            else:
                h = list(f)
                g[j] = h[j] = k
                recovered = F(data[tuple(g)], data[tuple(h)])
            assert rows[i][j] == recovered

    # An unused label in two factors gives a nonzero repeated-word coefficient.
    support = [set((i, k)) for i in range(k)]
    assert any(len(set(w)) < k for w in product(*support))
    return len(data)


def cycle_ratios(n):
    """Check the signs, complex-free gauges and dependence on label counts."""
    labels = range(n)
    h = [(-1) ** i * (1 + i) for i in labels]
    for r in (F(-2, 5), F(3, 7)):
        z = [[r * h[j] / h[i] if j != i else F(1) for j in labels] for i in labels]
        pairs = {z[i][j] * z[j][i] for i, j in permutations(labels, 2)}
        triples = {z[i][j] * z[j][k] * z[k][i] for i, j, k in permutations(labels, 3)}
        assert pairs == {r**2} and triples == {r**3}
        t, b = pairs.pop(), triples.pop()
        scale = b / t
        gauges = [1] + [z[0][i] / scale for i in range(1, n)]
        assert all(
            z[i][j] == scale * gauges[j] / gauges[i] for i, j in permutations(labels, 2)
        )
        for x, y in permutations(labels, 2):
            for j in labels:
                word = [y if i == j else x for i in labels]
                value = prod(z[i][letter] for i, letter in enumerate(word))
                assert value == r ** distance(labels, word) * F(
                    h[x] ** (n - 1) * h[y], prod(h)
                )


def full_length(n):
    """Check Y u_r as integer polynomials, with the common factor a omitted.

    The word has n-1 zeros and a single 1 at position 0. By relabelling
    positions other than 0 only one row per first label is needed.
    """
    labels = tuple(range(n))
    word = (1,) + (0,) * (n - 1)
    sums = []
    for a in labels:
        g = (a,) + tuple(i for i in labels if i != a)
        row = Counter()
        for f in permutations(labels):
            row[distance(f, g) + distance(f, word)] += 1
        sums.append(row)
    x, y, z = sums[:3]
    assert all(row == z for row in sums[3:])
    assert y != z
    # Coefficients of (Yu)_z - (Yu)_x = r ((Yu)_y - (Yu)_z).
    for degree in range(2 * n + 2):
        assert z[degree] - x[degree] == y[degree - 1] - z[degree - 1]
    return sum(map(sum, (r.values() for r in sums)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for n in range(3, 8):
        queries = sum(spare_label(n, k) for k in range(2, n))
        cycle_ratios(n)
        print(
            f"n={n}: {queries} injection values and {full_length(n)} polynomial terms"
        )
