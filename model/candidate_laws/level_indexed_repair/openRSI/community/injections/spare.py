"""Integer and rational controls for the spare-letter estimate."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, combinations
from math import comb, perm


def bound(n, k, s):
    assert 2 <= k < n and 0 < s < 1
    m = perm(n, k)
    R = sum(
        comb(k, j) * s ** (k - j) * (1 - s) ** j * perm(n - j, k - j)
        for j in range(k + 1)
    )
    return R, s**6 * (1 - s) ** (3 * k + 1) / (
        4096 * m * R**2 * k * k * (n - 1) * (n - k)
    )


def check(n, k):
    letters = range(n)
    f = tuple(range(k))
    words = list(permutations(letters, k))
    # Deterministic integer fixtures invariant under simultaneous relabelling.
    weights = {
        g: (1 + sum(x == y for x, y in zip(f, g, strict=True))) ** 2 for g in words
    }
    norm = sum(v * v for v in weights.values())
    delta = Q(norm - weights[f] ** 2, norm)
    first = Counter()
    rest = Counter()
    for g, y in weights.items():
        first[g[0]] += y * y
        rest.update({a: y * y for a in g[1:]})
    A = Q(first[0], norm)
    B = Q(sum(first[j] for j in range(1, k)), norm)
    C = 1 - A - B
    assert delta <= k * (B + C)
    if k == 2:
        assert B <= A + C
    p = sum(first[i] * rest[i] for i in letters)
    assert (
        Q(p, norm**2) == 2 * A * B + Q(k - 2, k - 1) * B * B + Q(k - 1, n - k) * C * C
    )
    assert Q(p, norm**2) >= delta**2 / (k * k * (n - k))
    # Check both assignments of the opposite corners of each minor.
    dets = 0
    for g, h in combinations(words, 2):
        if g[0] == h[0] or g[1:] == h[1:]:
            continue
        u = (g[0], *h[1:])
        v = (h[0], *g[1:])
        cross = weights.get(u, 0) * weights.get(v, 0)
        if g[0] in h[1:] or h[0] in g[1:]:
            assert cross == 0
        # Each diagonal may be encountered twice. Count the first only.
        if not cross or min(g, h) < min(u, v):
            dets += (weights[g] * weights[h] - cross) ** 2
    assert p <= 2 * dets
    for s in (Q(1, 10), Q(1, 2), Q(9, 10)):
        R, lower = bound(n, k, s)
        assert R == sum(
            s ** sum(i != j for i, j in zip(f, g, strict=True)) for g in words
        )
        previous = s**6 * (1 - s) ** (5 * k) / (2048 * len(words) ** 7 * n**k)
        assert previous < lower < 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n in range(3, 7):
        for k in range(2, n):
            check(n, k)
    print(
        "Ten injection sizes, three overlaps. Closed estimate at 3,2,1/2:",
        bound(3, 2, Q(1, 2))[1],
    )
