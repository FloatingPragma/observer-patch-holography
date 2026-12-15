"""One common-basis word per launch, stopped just after AB."""

from functools import lru_cache
from itertools import product

import numpy as np
from sympy import Matrix

from . import six_readings as read, six_way as src, steady_window as w

SCALE = 729 * 32


@lru_cache(maxsize=1)
def numerators():
    """Word probability slopes times 729 at launch, 4×729 after A, 32×729 after AB."""
    x = np.zeros((2, len(w.GROUP), len(src.PAIRS)), dtype=np.int64)
    for j, matching in enumerate(src.PAIRS):
        for switches in product((0, 1), repeat=3):
            perm = list(range(6))
            for (a, b), on in zip(matching, switches, strict=True):
                if on:
                    perm[a], perm[b] = b, a
            x[0, w.LOC[tuple(perm)], j] = -((-3) ** sum(switches))
    # A permutation contributes to a diagonal element when it fixes the word.
    fixed = np.stack(
        [np.all(read.WORDS == read.WORDS[:, p], axis=1) for p in w.GROUP], axis=1
    ).astype(np.int64)
    tables = []
    for layer in ((), (1, 3), (0, 2, 4)):
        for edge in layer:
            # Store conjugated coefficients. Conjugating T X T† gives
            # T† conjugate(X) T, precisely the pullback in twice().
            x = w.twice(x, edge)
        assert not np.any(fixed @ x[1])
        tables.append(fixed @ x[0])
    return tuple(tables)


@lru_cache(maxsize=1)
def inverse():
    """Exact map from the fifteen mean numerator differences to source coefficients."""
    d = numerators()[2]
    return SCALE * Matrix(d.T @ d).inv()


def estimate(test, reference):
    """Return the fifteen coefficients in six_way.NAMES order from two word tables."""
    raw = np.asarray([test, reference], dtype=float)
    if raw.shape != (2, 729) or not np.isfinite(raw).all() or np.any(raw < 0):
        raise ValueError("provide two rows of 729 finite nonnegative counts")
    totals = raw.sum(axis=1, keepdims=True)
    if not np.isfinite(totals).all() or np.any(totals <= 0):
        raise ValueError("each arm needs a finite positive total")
    p, q = raw / totals
    return np.asarray(inverse(), dtype=float) @ ((p - q) @ numerators()[2])
