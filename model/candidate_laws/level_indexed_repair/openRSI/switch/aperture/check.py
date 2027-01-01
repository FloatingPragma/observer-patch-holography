"""Recover all three work sections and the B entropy from each single release."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "books.py"))
EXPECTED = (
    ((138655, 53130, 20735), (53130, 139104, 54288), (20735, 54288, 142129)),
    ((138655, 52965, 20240), (52965, 135783, 51888), (20240, 51888, 135424)),
)


def census(which):
    """Root the measured tree at A. Compute determinant and source-column gcd."""
    from math import gcd

    children = defaultdict(list)
    for i, p in enumerate((0, 1, *B["PARENTS"][which]), 1):
        children[p].append(i)

    def branch(i):
        if i == -1:
            return 1, 0, 1
        (d, f, g), (e, h, k) = [
            branch(j) for j in children[i] + [-1] * (2 - len(children[i]))
        ]
        return 3 * d * e - f * e - h * d, d * e, gcd(g * e, k * d)

    size, first, common = branch(0)
    assert size == B["SIZE"][which] and first == 138655 and common == 1
    d, f, _ = branch(3)
    e, h, _ = branch(7)
    return 3 - F(f, d), 3 - F(h, e), d * e


def log_bounds(x):
    """Enclose a positive logarithm, using only rational numbers."""
    t = (F(x) - 1) / (x + 1)
    assert 0 <= t < 1
    lo = 2 * sum(t**i / i for i in range(1, 50, 2))
    return lo, lo + 2 * t**51 / (51 * (1 - t * t))


def entropy(row):
    n = sum(row)
    return tuple(sum(F(v, n) * log_bounds(F(n, v))[j] for v in row) for j in (0, 1))


def middle(hist, a, c, delta):
    """Outside setting, then B door. No redraw or sampling assumption."""
    groups = defaultdict(Counter)
    for (i, j, k), num in hist.items():
        groups[i, k][j] += num
    sizes = Counter()
    for (i, k), g in groups.items():
        assert set(g) == (
            {0, 1, 2} - ({0} if i == 2 else set()) - ({1} if k == 2 else set())
        )
        assert len(set(g.values())) == 1
        sizes[len(g)] += g.total()
    n = hist.total()
    assert tuple(F(sizes[i], n) for i in range(1, 4)) == (
        delta,
        2 * (a + c - 2) * delta,
        3 * (a - 1) * (c - 1) * delta,
    )
    return tuple(
        sum(F(v, n) * log_bounds(F(i))[j] for i, v in sizes.items()) for j in (0, 1)
    )


def read(which):
    hist, doors, m, r, ticks, cost = B["tour"](which)
    assert doors == [[3, 7, 5], [4, 6, -1], [-1, 11, 5]]
    n = hist.total()
    a, c, d = census(which)
    delta = F(d, n)
    assert delta == F(55, 822) == 1 / (3 * a * c - a - c)
    assert (ticks, cost) == (8 * n - 3 * r, 55 * n - 21 * r)
    assert 3 * m - r == d and (F(n + m, r), F(m, d)) == (a, c)
    assert m == [53130, 52965][which] and r == 138655
    # Independently trace the three selected paths. The two outer trees
    # cannot return across their attachment in an admissible last-door tree.
    measured = [[0] * 3 for _ in range(3)]
    margins = [Counter() for _ in range(3)]
    hits = Counter()
    for state in product(range(3), repeat=3):
        i, j, k = state
        x, z = int(i == 1), int(k == 1)
        legal = not ((i == 2 and j == 0) or (k == 2 and j == 1))
        count = hist[state]
        assert count == d * (a - 2) ** x * (c - 2) ** z * int(legal)
        if not count:
            continue
        selected = (i == 0, j == 2, k == 0)
        for col in range(3):
            margins[col][state[col]] += count
            if all(selected[t] for t in range(3) if t != col):
                hits[col] += count
            y = col
            for _ in range(3):
                if selected[y]:
                    measured[col][y] += count
                    break
                y = doors[y][state[y]] - 4
                if not 0 <= y < 3:
                    break
            else:
                raise AssertionError("Cyclic comparison")
    assert tuple(map(tuple, measured)) == EXPECTED[which]
    assert hist[0, 2, 0] == d
    assert (hits[0], hits[1], hits[2]) == (d * a, d * 3, d * c)
    assert F(hits[1], n) == F(55, 274)
    matrix = ((3 * c - 1, c, 1), (c, a * c, a), (1, a, 3 * a - 1))
    for i in range(3):
        assert measured[i] == [v * d for v in matrix[i]]
        j, k = [u for u in range(3) if u != i]
        assert n * hits[i] == measured[j][j] * measured[k][k] - measured[j][k] ** 2
    assert [margins[1][i] for i in (0, 2, 1)] == [
        [85974, 139104, 84816],
        [82818, 135783, 83895],
    ][which]
    assert (margins[1][0], margins[1][1], margins[1][2]) == (
        d * c * (a - 1),
        d * a * (c - 1),
        d * a * c,
    )
    return a + c, [entropy(v.values()) for v in margins] + [middle(hist, a, c, delta)]


def main():
    assert B["short_control"](0) == (3444, [])
    assert B["short_control"](1) == (3461, [2463])
    (x, h), (y, j) = map(read, (0, 1))
    assert y - x == -F(243, 7630480)
    for label, (start, u), (v, w), (low, high) in zip(
        ("A", "B", "C", "B given both neighbours"),
        h,
        j,
        ((-6091000, -6090000), (1514, 1515), (6134000, 6135000), (1727, 1728)),
        strict=True,
    ):
        assert low < 10**9 * (v - u) <= 10**9 * (w - start) < high
        print(label, "entropy change", float(v - u))
    print(
        "Same volume 55/822. Same B area factor 55/274. All forecast comparisons passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
