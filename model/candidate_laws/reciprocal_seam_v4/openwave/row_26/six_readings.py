"""Read the 15 six-way contrasts on fresh copies in two fixed qutrit bases."""

from functools import lru_cache
from itertools import product

import numpy as np
from sympy import ImmutableMatrix, Rational, zeros

from .six_way import PAIRS

# Rows are six letters in lexicographic order. Columns follow six_way.NAMES.
WORDS = np.array(list(product(range(3), repeat=6)), dtype=int)
PRODUCTS = np.stack(
    [
        np.prod([3 * (WORDS[:, i] == WORDS[:, j]) - 1 for i, j in edges], axis=0)
        for edges in PAIRS
    ],
    axis=1,
)


def active(blue):
    """A matching contributes precisely when every edge stays in one basis."""
    return tuple(
        k
        for k, edges in enumerate(PAIRS)
        if all((i in blue) == (j in blue) for i, j in edges)
    )


def settings(n):
    """Blue sites in each setting. Remaining sites use the fixed red basis."""
    if n == 4:
        return ((), (0, 1), (0, 2), (0, 3))
    if n == 5:
        return tuple((0, j) for j in range(1, 6))
    raise ValueError("choose four or five settings")


@lru_cache(maxsize=2)
def decoder(n):
    """Exact inverse on the retained product means, stacked by setting."""
    groups = tuple(active(blue) for blue in settings(n))
    out = zeros(len(PAIRS), sum(map(len, groups)))
    offset = 0
    seen = set()
    for sites, group in zip(settings(n), groups, strict=True):
        if sites:
            for i in group:
                for j, k in enumerate(group):
                    out[i, offset + j] = Rational(4 * int(i == k) - 1, 16)
            seen.update(group)
        offset += len(group)
    for i, edges in enumerate(PAIRS):
        if i in seen:
            continue
        # Remaining matchings have 04 or 05. Isolate using a4 or a5, a=1,2,3.
        edge = next((a, b) for a, b in edges if 1 <= a <= 3 and b >= 4)
        for j, other in enumerate(PAIRS):
            out[i, j] = Rational(6 * int(edge in other) - 1, 48)
            if edge in other and j != i:
                assert j in seen
                out[i, :] -= out[j, :]
    return ImmutableMatrix(out)


def estimate(test, reference):
    """Two tables of word counts (or frequencies), one 729-entry row per setting."""
    x, y = (np.asarray(z, dtype=float) for z in (test, reference))
    if x.shape != y.shape or x.ndim != 2 or x.shape[1] != len(WORDS):
        raise ValueError("provide matching rows of 729 counts")
    n = len(x)
    menu = settings(n)
    for raw in x, y:
        if (
            not np.isfinite(raw).all()
            or np.any(raw < 0)
            or np.any(raw.sum(axis=1) <= 0)
        ):
            raise ValueError(
                "each row needs finite nonnegative counts and positive total"
            )
    delta = x / x.sum(axis=1, keepdims=True) - y / y.sum(axis=1, keepdims=True)
    readings = np.concatenate(
        [
            row @ PRODUCTS[:, active(sites)]
            for sites, row in zip(menu, delta, strict=True)
        ]
    )
    return np.asarray(decoder(n), dtype=float) @ readings
