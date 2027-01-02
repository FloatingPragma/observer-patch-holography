"""Exact three-coordinate checks for SETTINGS.md. Run with python3 -IBS settings.py."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def signs(n):
    return tuple(product((1, -1), repeat=n))


SETTINGS = tuple((1, *s) for s in signs(2))
AXES = range(3)


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def multiply(a, b):
    """Row-major 2 by 2 matrices."""
    return tuple(
        a[2 * i] * b[j] + a[2 * i + 1] * b[2 + j]
        for i, j in product(range(2), repeat=2)
    )


def bell():
    """For vec(U)/sqrt(2) check all identity and Pauli product moments."""
    # Store Y = iJ as J. Its phase matters in the YY product.
    identity, x, j, z = (1, 0, 0, 1), (0, 1, 1, 0), (0, -1, 1, 0), (1, 0, 0, -1)
    basis = (identity, x, j, z)
    for a, b in product(basis, repeat=2):
        assert dot(a, b) == 2 * (a == b)
        if a == b:
            assert multiply(a, b) == tuple((-1 if a == j else 1) * v for v in identity)
        elif identity not in (a, b):
            assert multiply(a, b) == tuple(-v for v in multiply(b, a))
    labels = set()
    for u in basis:
        label = []
        for a, b in product(basis, repeat=2):
            # (a tensor b) vec(U) = vec(a U b^T).
            image = multiply(multiply(a, u), (b[0], b[2], b[1], b[3]))
            if a != b:
                assert dot(u, image) == 0
            elif a != identity:
                s = dot(u, image) // 2
                assert abs(s) == 1 and image == tuple(s * v for v in u)
                label.append(-s if a == j else s)
        labels.add(tuple(label))
    assert labels == {b for b in signs(3) if prod(b) == -1}
    return labels


def match(roots, labels, shared):
    """Count the entire classical table and compare to the lossy Bell table."""
    w = dot(roots, roots)
    total = w if shared else sum(roots) ** 2
    for x, z in product(SETTINGS, repeat=2):
        counts = Counter()
        for i, j, (s, t) in product(AXES, AXES, signs(2)):
            if shared and i != j:
                continue
            a, c = s * x[i], t * z[j]
            mass = roots[i] * roots[j]
            if i != j:
                counts[a, None, c] += 2 * mass
            else:
                for b in labels:
                    if b[i] == s * t:
                        counts[a, b, c] += mass
        # Four sign pairs and two equiprobable reports on each match.
        assert sum(counts.values()) == 8 * total
        for a, c in signs(2):
            assert counts[a, None, c] == 2 * (total - w)
            for b in labels:
                moment = sum(roots[i] ** 2 * b[i] * x[i] * z[i] for i in AXES)
                assert 2 * counts[a, b, c] == w + a * c * moment
    return F(w, total)


def bound(lhs, gap):
    """Exact comparison with (4 + sqrt(5)) times the gap."""
    assert gap >= 0 and max(lhs - 4 * gap, 0) ** 2 <= 5 * gap**2


def robust():
    """Enumerate every pair of deterministic outer responses and every sign label."""
    vectors = []
    for f in signs(4):
        u = tuple(F(dot(f, column), 4) for column in zip(*SETTINGS))
        v = dot(u, u)
        bound(v - sum(a**4 for a in u), 1 - v)
        vectors.append(u)
    sharp = False
    for u, v, b in product(vectors, vectors, signs(3)):
        ell = tuple(b[i] * u[i] * v[i] for i in AXES)
        gap = 1 - sum(ell)
        bound(sum(abs(a) - a**2 for a in ell), gap)
        both = tuple(abs(a) == 1 for a in ell)
        if not gap:
            assert sum(both) == 1
        for i in AXES:
            excess = ell[i] - both[i]
            assert excess <= gap
            if prod(b) == -1 and excess == gap > 0:
                sharp = True
    assert sharp  # A smaller coefficient fails even on an allowed Bell label.


def asymmetric(labels):
    """Keep any two settings on the left and all four on the right."""
    for x0, x1 in combinations(SETTINGS, 2):
        for choice, z in product(range(2), SETTINGS):
            counts = Counter()
            for guess, i, (s, t) in product((-1, 1), AXES, signs(2)):
                a, c = s * (guess if choice else 1), t * z[i]
                if guess != x0[i] * x1[i]:
                    counts[a, None, c] += 2
                    continue
                for b in labels:
                    if b[i] == s * t * x0[i]:
                        counts[a, b, c] += 1
            assert sum(counts.values()) == 48
            x = (x0, x1)[choice]
            for a, c in signs(2):
                assert counts[a, None, c] == 6
                for b in labels:
                    moment = sum(b[i] * x[i] * z[i] for i in AXES)
                    assert 2 * counts[a, b, c] == 3 + a * c * moment


def reduced():
    """Check orthogonality and column isolation after undoing row signs."""
    u = [(1,)]
    for d in range(2, 13):
        if len(u) < d:
            ut = list(zip(*u))
            u = [r + r for r in u] + [tuple(-a for a in r) + r for r in ut]
        assert d <= len(u) < 2 * d
        v = [tuple(-a for a in r) for r in zip(*u)]
        for rows in (u, u + v):
            normalized = [tuple(r[0] * a for a in r[:d]) for r in rows]
            cols = list(zip(*normalized))
            for i, j in product(range(d), repeat=2):
                assert dot(cols[i], cols[j]) == len(rows) * (i == j)
        for i, j in product(range(d), repeat=2):
            assert u[i][j] - v[i][j] == 2 * (i == j)


def check():
    labels = bell()
    for roots, critical in [((1, 1, 1), F(1, 3)), ((1, 2, 3), F(7, 18))]:
        assert match(roots, labels, False) == critical
        # Sharing the coordinate bypasses the independent-source bound.
        assert match(roots, labels, True) == 1 > critical
    asymmetric(labels)
    reduced()
    robust()
    print("Bell table and match rates 1/3, 7/18 verified. Both error bounds checked.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
