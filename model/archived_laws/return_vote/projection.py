"""Exact checks of Return Vote on five and six contacts. See A3.md.

A pair (A, B) represents A + B sqrt(5). Entries are Python integers,
including during matrix multiplication. No sampled frequencies enter here.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod

import numpy as np

from .frames import R, opposite, ports
from .law import circuit, vertices

WORDS = tuple(product(ports, (-1, 1)))
N = len(WORDS)


def transfer():
    """Return 5(1 + z_u · z_v) on the 24 signed words, retaining both aliases."""
    real = np.empty((N, N), dtype=object)
    root = np.empty_like(real)
    for i, (p, s) in enumerate(WORDS):
        for j, (q, t) in enumerate(WORDS):
            # The vertex code 2 means phi. Accumulate a + b phi using phi² = 1 + phi.
            a = b = 0
            for x, y in zip(vertices[p], vertices[q], strict=True):
                sign = (x * y > 0) - (x * y < 0)
                a += sign * (abs(x * y) in (1, 4))
                b += sign * (abs(x * y) in (2, 4))
            # Divide by 2 + phi. The two possible magnitudes are 1 and 1/sqrt(5).
            if q == p or q == opposite[p]:
                assert (a, b) == ((2, 1) if q == p else (-2, -1))
                real[i, j], root[i, j] = 5 + 5 * b * s * t, 0
            else:
                assert (a, b) == ((0, 1) if q in R[p] else (0, -1))
                real[i, j], root[i, j] = 5, b * s * t
    return real, root


def multiply(left, right, *, entrywise=False):
    """Multiply matrices over the integer pairs, optionally entry by entry."""
    a, b = left
    c, d = right
    op = np.multiply if entrywise else np.matmul
    return op(a, c) + 5 * op(b, d), op(a, d) + op(b, c)


def vote_fraction(m):
    """Run the actual return on every vector of initial votes and link signs."""
    if m not in (5, 6):
        raise ValueError("Expected a pentagon or hexagon")
    order = tuple(range(m))
    forward = {i: (i + 1) % m for i in order}
    signs = list(product((-1, 1), repeat=m))
    h = 2**m - (comb(m, m // 2) if m % 2 == 0 else 0)
    for links in signs:
        z = dict(enumerate(links))
        adopt, certified = Counter(), Counter()
        for incoming in signs:
            x = dict(enumerate(incoming))
            if all(x[forward[i]] == z[i] * x[i] for i in order):
                certified[incoming] += 1
            chosen, sums, back = circuit(order, forward, x, z)
            assert all(back[i] == prod(links) * x[i] for i in order)
            if prod(links) < 0 or sums[0] == 0:
                assert all(chosen[i] == 0 for i in order)
            else:
                assert all(chosen[i] * sums[i] > 0 for i in order)
                adopt[tuple(chosen[i] for i in order)] += 1
        assert len(certified) == (2 if prod(links) > 0 else 0)
        assert adopt == Counter({y: h // 2 for y in certified})
    return Fraction(h, 2**m)


def check(m):
    """Contract the whole corner and its adjacent marginal without a 24^m table."""
    h = vote_fraction(m)
    edge = transfer()
    path = edge
    for _ in range(m - 2):
        path = multiply(path, edge)
    # Each ordered pair contributes the direct edge times the path back.
    real, root = multiply(edge, (path[0].T, path[1].T), entrywise=True)
    total = real.sum()
    assert root.sum() == 0
    scale = 5 * N
    normalizer = Fraction(total, scale**m)
    assert normalizer == 1 + Fraction(1, 3 ** (m - 1))
    # The independent reference gives 1/48 per edge before its contrast.
    certified = Fraction(total, (2 * scale) ** m)
    live = h * normalizer / 2
    assert live == certified * h * 2 ** (m - 1)

    # Check all 24² pairs. For D=5 z_u·z_v, the numerator is proportional
    # to (5+D)(5*3^(m-2)+D). Retain exact zeros on opposite directions.
    a, b = edge
    predicted = multiply(edge, (a + 5 * (3 ** (m - 2) - 1), b), entrywise=True)
    for observed, formula in zip((real, root), predicted, strict=True):
        assert np.array_equal(
            observed * N**2 * 25 * (3 ** (m - 1) + 1), formula * total * 3
        )
    assert all(v * N == total for v in real.sum(axis=1))
    assert all(v == 0 for v in root.sum(axis=1))
    same = Fraction(real[a == 10].sum(), total)
    raw = Fraction(a[a == 10].sum(), a.sum())
    assert raw == Fraction(1, 6) < same
    # Expected dot product with the first signed axis under the closed law.
    dot, irrational = multiply((real, root), (a - 5, b), entrywise=True)
    assert irrational.sum() == 0
    mean = Fraction(dot.sum(), 5 * total)
    assert mean == 2 * same
    return dict(
        normalizer=normalizer,
        non_tie=h,
        certified=certified,
        live=live,
        same=same,
        raw=raw,
        mean_dot=mean,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the exact checks with assertions enabled")
    for size in (5, 6):
        print(size, *(f"{key}={value}" for key, value in check(size).items()))
