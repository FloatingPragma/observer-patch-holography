"""Realize the optimal range comparison. Floating point enters only after certification."""
from itertools import permutations

import numpy as np

from . import incidence, ranges


def coordinates(chart):
    """Three columns in the frame of the first recovered triple."""
    e, owner, ring = incidence.contacts(chart)
    u, v, _ = incidence.directions(e)
    gram = u + v/np.sqrt(5)
    frame = np.flatnonzero(e[0])
    basis = np.linalg.cholesky(gram[np.ix_(frame, frame)])
    directions = np.linalg.solve(basis, gram[frame]).T
    _, cosines, small, large, offsets = ranges.constants()
    c, a, r, beta = [float(sum(pair)/2) for pair in (cosines, small, large, offsets)]
    hubs = owner @ e @ directions / (3*c)
    radii = np.where(ring.any(1) | (len(chart) == 20), a, r)
    positions = radii[:, None]*hubs + beta*ring@directions
    return positions, directions


def matches(source, target):
    """All direction names preserving the ordered Gram classes, signs included."""
    # The first three distinct mutually adjacent axes form an independent frame.
    frame = next(p for p in permutations(range(12), 3)
                 if all(source[p[i], p[i-1]] == 1 for i in range(3)))
    for anchors in permutations(range(12), 3):
        if not all(target[anchors[i], anchors[i-1]] == 1 for i in range(3)):
            continue
        keys = {tuple(key): i for i, key in enumerate(target[:, anchors])}
        if len(keys) != 12:
            continue
        table = tuple(keys.get(tuple(key), -1) for key in source[:, frame])
        if len(set(table)) == 12 and -1 not in table:
            if np.array_equal(source, target[np.ix_(table, table)]):
                yield table
