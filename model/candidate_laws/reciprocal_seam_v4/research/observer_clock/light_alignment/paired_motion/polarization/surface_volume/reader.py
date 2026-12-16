"""Reconstruct joint addresses and test what their endpoint readings determine."""

from itertools import combinations
from math import factorial

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ...bulk import repeat


def addresses(data, optical):
    points = data.optics if optical else data.positions
    integers = np.rint(points @ np.linalg.inv(repeat.BASIS)).astype(int)
    np.testing.assert_allclose(integers @ repeat.BASIS, points, rtol=0, atol=1e-8)
    screen = {}
    for side in range(2):
        for terminal, pos in zip(data.terminals[:, side], integers, strict=True):
            address = (int(pos[0]), int(pos[1+side]))
            if screen.setdefault(int(terminal), address) != address:
                raise ValueError("A surface name changed between partners")
    restored = []
    for a, b in data.terminals:
        h, left = screen[a]
        other, right = screen[b]
        if h != other:
            raise ValueError("Missing common address")
        restored.append((h, left, right))
    np.testing.assert_array_equal(integers, restored)
    return integers


def rectangle(data, positions):
    """For each lower pair take the two most widely separated common partners."""
    links = {}
    for i, (left, right) in enumerate(data.terminals):
        links.setdefault(left, {})[right] = i
    best, count = None, 0
    for a, b in combinations(sorted(links), 2):
        common = links[a].keys() & links[b].keys()
        if len(common) < 2:
            continue
        count += len(common)*(len(common)-1)//2
        order = sorted(common, key=lambda x: positions[links[a][x], 2])
        c, d = order[0], order[-1]
        ix = (links[a][c], links[b][d], links[a][d], links[b][c])
        span = np.ptp(positions[list(ix)], axis=0)
        candidate = (int(span[1]*span[2]), ix)
        if best is None or candidate > best:
            best = candidate
    if best is None:
        raise ValueError("No matching ambiguity on four reports")
    product, ix = best
    indices = np.array(ix)
    table = data.terminals[indices]
    np.testing.assert_array_equal(np.sort(table[:2], axis=0), np.sort(table[2:], axis=0))
    squared = ((positions[indices] @ repeat.BASIS)[:, 2]**2).reshape(2, 2).mean(axis=1)
    if abs(squared[0]-squared[1]) != product/4:
        raise ValueError("Depth did not resolve the two matchings")
    return dict(count=count, indices=indices, reports=data.reports[indices],
                names=data.labels[table], coordinates=positions[indices], squared=squared)


def census(data, positions):
    n = len(data.labels)
    a, b = data.terminals.T
    edges = coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    groups = int(connected_components(edges, directed=False, return_labels=False))
    h, left, right = positions.T
    matches, full, largest = 0, 0, 0
    for i in np.unique(h):
        rows = np.where(h == i)[0]
        l, r = np.unique(left[rows]), np.unique(right[rows])
        matches += len(l)*len(r)
        if len(rows) == len(l)*len(r):
            full += 1
        # A complete square in this registered column requires k!
        # distinct names for the different simultaneous matchings.
        partners = {j: set(right[rows[left[rows] == j]]) for j in l}
        for start in range(len(l)):
            common = set(r)
            for stop in range(start, len(l)):
                common.intersection_update(partners[l[stop]])
                size = stop-start+1
                if len(common) < size:
                    break
                largest = max(largest, size)
    return dict(names=n, reports=len(a), components=groups, rank=n-groups,
                missing=len(a)-n+groups, possible=matches, full=full,
                columns=len(np.unique(h)), square=largest, alternatives=factorial(largest),
                rectangle=rectangle(data, positions))
