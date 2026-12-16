"""Mark the dispersed contacts inside each actual two-surface booking."""

from itertools import product

import numpy as np

from .. import reader
from ..matching import bands


def digits(L):
    """Centred representatives in (h, l, r-l). Ties go to the negative end."""
    index = np.arange(L**3)
    balanced = []
    for _ in range(3):
        value = (index+L//2) % L-L//2
        balanced.append(value)
        index = (index-value)//L
    delta, minus_h, minus_left = balanced
    t = np.column_stack((-minus_h, -minus_left, delta-minus_left))
    if not np.all((t @ bands.partner(L)) % L**3 == np.arange(L**3)):
        raise ValueError("Residue and address disagree")
    return t


def origin(L):
    """Translate the matching so it crosses both kinds of diagonal seam."""
    return (L+1) % L**3


def anchors(L, shift):
    """For small direct replays. The row at (h,l) gives the paying right mark."""
    n = L**3
    h, left = np.indices((n, n)).reshape(2, -1)
    return np.column_stack((h, left, (L*h+(1+L**2)*left+shift) % n))


def traffic(data, optical):
    x = reader.addresses(data, optical)
    i, j = data.edges.T
    steps = x[j]-x[i]
    vectors, count = np.unique(np.vstack((steps, -steps)), axis=0, return_counts=True)
    return {tuple(row): int(size) for row, size in zip(vectors, count, strict=True)}


def interval(n, step):
    return np.arange(n-step, n) if step > 0 else np.arange(-step)


def carries(L, step, shift):
    """Exact counts for every nonzero coarse carry on the n² paid anchors."""
    n = L**3
    h, left, right = [interval(n, int(z)) for z in step]
    a, b, c = len(h), len(left), len(right)
    if max(a, b, c) > n:
        raise ValueError("Anchor jumped beyond an adjacent booking")
    # Any h and l, or h and r, determine a unique paid pair. At
    # fixed l,r there are L solutions for h when r = l + shift modulo L.
    common = L*int(np.bincount((left+shift) % L, minlength=L)
                   @ np.bincount(right % L, minlength=L))
    r = (L*h[:, None]+(1+L**2)*left[None, :]+shift) % n
    triple = int((r >= n-c).sum() if step[2] > 0 else (r < c).sum())
    counts = [a*n-a*b-a*c+triple, b*n-a*b-common+triple, a*b-triple,
              c*n-a*c-common+triple, a*c-triple, common-triple, triple]
    if min(counts) < 0 or sum(counts) > n*n:
        raise ValueError("Invalid carry counts")
    sign = np.sign(step)
    return {tuple(sign*((mask >> np.arange(3)) & 1)): weight
            for mask, weight in enumerate(counts, 1) if weight}


def moves(L, step, offsets):
    """The proposed displacement of the paid anchor for each relative position."""
    n = L**3
    dest = (np.arange(n)+step @ bands.partner(L)) % n
    jump = offsets+step-offsets[dest]
    return dest, jump


def cuts(L, directions, routes, size, offset):
    """Count every attempt on one physical frame. All frames permute this list."""
    offsets = digits(L)
    n = L**3
    missed = np.zeros((len(directions), n))
    reached = {k: 0 for k in routes}
    cache = {}
    total = 0
    for i, step in enumerate(directions):
        _, jump = moves(L, step, offsets)
        rows = np.flatnonzero(np.any(jump, axis=1))
        if not len(rows):
            continue
        kinds, ids, counts = np.unique(jump[rows], axis=0, return_inverse=True, return_counts=True)
        for k, shift in enumerate(kinds):
            key = tuple(shift)
            if key not in cache:
                cache[key] = carries(L, shift, offset)
            fails = 0
            for move, weight in cache[key].items():
                if move in reached:
                    reached[move] += weight*int(counts[k])
                fails += weight*(size-routes.get(move, 0))
            missed[i, rows[ids == k]] = fails/(size*n*n)
            total += fails*int(counts[k])
    return missed, dict(attempts=size*n**3*len(directions), misses=total,
                        covered=sum(v > 0 for v in reached.values()),
                        least_per_leg=min(reached.values()))


def direct_sites(L, coordinates, grouped):
    """Label the complete small chart without ever expanding the large one."""
    n = L**3
    if grouped:
        cell = (anchors(L, origin(L))[:, None]+digits(L)[None, :]).reshape(-1, 3)
    else:
        cell = np.array(list(product(range(n), repeat=3)))
    x = (n*coordinates[:, None, :]+cell[None, :, :]).reshape(-1, 3)
    if len(np.unique(x, axis=0)) != len(x):
        raise ValueError("Fine addresses overlap")
    return x
