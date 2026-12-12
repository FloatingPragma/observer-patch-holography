"""Compress release derivatives, retaining the paths that leave the 90 words."""

from collections import defaultdict
from itertools import product

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source import (
    measure as m,
)

k = m.band.k


def chart():
    sites, _, _ = k.inventory()
    outer = sorted({v for x in sites for v in k.neighbours(x)} - set(sites))
    full = sites + tuple(outer)
    edges = sorted(
        {
            tuple(sorted((i, full.index(v))))
            for i, x in enumerate(sites)
            for v in k.neighbours(x)
        }
    )
    assert all((x + 2 * y) % 3 == 0 for x, y in full)
    return [(x + 2 * y) // 3 for x, y in full], edges, len(outer)


def links(w, pos, edges):
    """Every nontrivial output and its coefficients in 2H and 8Y, as integers."""
    diag, weighted = 0, 0
    for i, j in edges:
        if w[i] == w[j]:
            continue
        midpoint = pos[i] + pos[j] - 3
        swing = k.swap_term(w[i], w[j])
        target = list(w)
        target[i], target[j] = swing.left, swing.right
        diag += 1
        weighted += midpoint
        yield tuple(target), -1, -midpoint
    yield w, diag, weighted


def response(words):
    pos, edges, n = chart()
    extended = [w + (k.UPPER,) * n for w in words]

    def address(w):
        return tuple(
            sum(x for s, x in zip(w, pos, strict=True) if s in group)
            for group in ((1, 2, 3, 5), (5,), (1, 2, 3))
        )

    y = [address(w) for w in extended]
    paths = defaultdict(list)
    for i, w in enumerate(extended):
        for target, h, e in links(w, pos, edges):
            paths[target].append((i, h, e))
    # All three operators are on the full releases before final compression.
    matrices = np.zeros((5, len(words), len(words)), dtype=np.int64)
    for z, entries in paths.items():
        final = address(z)
        for (i, a, _), (j, b, _) in product(entries, repeat=2):
            for t, x in enumerate(final):
                matrices[t, i, j] += a * b * (2 * x - y[i][t] - y[j][t])
        for z2, h, e in links(z, pos, edges):
            for i, a, b in entries:
                for j, c, d in paths.get(z2, ()):
                    matrices[3, i, j] += 2 * a * c * e - h * (b * c + a * d)
                    matrices[4, i, j] += 2 * b * d * h - e * (a * d + b * c)
    assert not matrices[0].any()
    assert np.array_equal(matrices[1], -matrices[2])
    assert np.array_equal(matrices, matrices.transpose(0, 2, 1))
    states = np.eye(3, dtype=np.int64)[[m.band.label(w) for w in words]]
    assert np.array_equal(states.T @ states, 30 * np.eye(3))
    compressed = states.T @ matrices @ states
    return compressed, np.array(y) / 2
