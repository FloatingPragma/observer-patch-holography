"""Cross-check the finite reduction and arithmetic independently of the proof search."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

A = run_path(str(Path(__file__).with_name("analytic.py")))
X = Q(4, 11)


def generators():
    """Enumerate deterministic streams with a path and a loop of total size four."""
    out = set()
    for labels in product("01", repeat=4):
        for start in range(4):
            w = "".join(labels)
            out.add((w + w[start:] * 13)[:17])
    words = set()
    for length in range(5, 18):
        small = {w[: length - 1] for w in out}
        large = {w[:length] for w in out}
        words.update(
            w + b
            for w in small
            if w[0] == "0"
            for b in "01"
            if w[1:] + b in small and w + b not in large
        )
    return words


def survives(w, g):
    """Try all witness tuples before exclusions, using explicit suffixes."""

    def differ(i, j):
        return not (w[i:].startswith(w[j:]) or w[j:].startswith(w[i:]))

    def early(i, j, n):
        return differ(i, j) and w[i : i + n] != w[j : j + n]

    if any(
        g[i] == g[j] and early(i, j, j - i) for i, j in combinations(range(len(w)), 2)
    ):
        return False
    groups = [{i for i in range(5) if g[i] == v} for v in range(4)]
    if any(len(S) > 2 for S in groups):
        return False
    pairs = [sorted(S) for S in groups if len(S) == 2]
    last = max(j for i, j in pairs)
    if any(early(i, j, last - j) for i, j in pairs):
        return False

    def permit(i, j, v):
        if v == g[j] or len(groups[v]) >= 2:
            return False
        for s, z in enumerate(g):
            if z != v:
                continue
            if differ(s, j) and differ(s, 2 * j - i):
                return False
            if early(s, j, max(0, i - s, s - j)):
                return False
            if len(pairs) > 1:
                continue
            ell = s + j - i
            if i < s < j and w[s] != w[j] and ell < 5 and early(s, ell, j - i):
                return False
            if j == i + 1 and s == j + 1 and ell < 5 and w[s] != w[ell]:
                return False
        return True

    for vs in product(range(4), repeat=len(pairs)):
        if len(vs) == 2 and vs[0] == vs[1]:
            left, right = [(j, 2 * j - i) for i, j in pairs]
            if all(differ(a, b) for a in left for b in right):
                continue
        if all(permit(i, j, v) for (i, j), v in zip(pairs, vs, strict=True)):
            return True
    return False


def enumeration():
    words = generators()
    assert words == set(A["shortest"]()) and len(words) == 16
    n = 0
    for w in words - {"00001"}:
        # Allow every four-coloring, then quotient by the order of first appearance.
        actual = set()
        for g in product(range(4), repeat=len(w)):
            if survives(w, g):
                names = list(dict.fromkeys(g))
                actual.add(tuple(names.index(x) for x in g))
        expected = {g for g in A["assignments"](w) if A["remains"](w, g)}
        assert actual == expected
        n += len(actual)
    assert n == 11


def arithmetic():
    masses = {
        (k, m): comb(k + m - 1, m) * Q(k, k + m) ** k * Q(m, k + m) ** m
        for k in range(1, 5)
        for m in range(1, 6 - k)
    }
    assert len(masses) == 10 and max(masses.values()) == Q(4, 5) ** 5 < X
    rows = [
        [5, 14, 1, 8],
        [44, 66, -30, 36],
        [145, 64, -100, 60],
        [222, -52, -12, 36],
        [172, 16, 120],
        [104, 144],
        [64],
    ]
    # Degree at most six in r and three in s. A rectangular grid proves equality.
    for r, s in product(range(7), range(4)):
        d = 1 + 2 * r
        a = 4 * d - r * s
        b = (4 + r + s) * d
        p = b - a
        q = a + 2 * b - 11 * d
        poly = 4 * q * (a * q + b * p) - 11 * d * (q + p) ** 2
        assert poly == sum(
            c * r**i * s**j for i, row in enumerate(rows) for j, c in enumerate(row)
        )
    for row in rows:
        assert row[0] + sum(min(c, 0) for c in row[1:]) > 0
        assert all(
            sum(c * comb(i, j) for i, c in enumerate(row) if i >= j) > 0
            for j in range(len(row))
        )
    assert Q(1, 4) + (Q(3, 4) - X) ** 2 / (4 * X) < X
    assert Q(1, 4) + 4 * (X - Q(1, 4)) * (1 - X - Q(1, 2)) < X
    for y, c in ((X, Q(3, 11)), (Q(2, 5), X)):
        assert y * (y - c) >= (1 - y - c) ** 2 / 4
    assert (1 - Q(5, 8)) / 4 - Q(1, 11) == Q(1, 352)
    for b in range(3):
        assert (
            X**2 + X * b + b * b - b - Q(3, 11) * (2 * X + b - 1) == (b - Q(5, 11)) ** 2
        )


def check():
    enumeration()
    arithmetic()
    print(
        "16 factors, 11 assignments, 10 tick masses and exact polynomial checks passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
