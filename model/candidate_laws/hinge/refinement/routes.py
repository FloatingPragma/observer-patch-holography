"""Sign comparisons reconstructed from the homes' first incoming words."""

from collections import deque

import numpy as np


def observed(first):
    """For each local lane return the outgoing comparison at that home."""
    if np.any(first == 0):
        raise ValueError("A zero receipt has no orientation")
    return -np.sign(first).astype(np.int8)


def routes(fine, first):
    """Two signed transports, with the old sign convention, and the internal frames."""
    sign = observed(first)
    if not np.array_equal(sign[fine.across, fine.back], -sign):
        raise ValueError("Facing reports disagree")
    # Outer children 0,1,2 each face the central child on side 1.
    outer = np.arange(fine.n_homes).reshape(-1, 4)[:, :3]
    stem = -sign[outer, 1]

    def channel(children, side):
        other = fine.across[children, side]
        return (-sign[children, 1]) * sign[children, side] * (-sign[other, 1])

    return channel(outer, 0), channel(np.roll(outer, -1, axis=1), 2), stem


def expand(fine, table, stem):
    """Invert the comparison map on an agreed scalar table."""
    if not np.all(np.abs(table) == 1) or not np.all(np.abs(stem) == 1):
        raise ValueError("Expected complete signed reports")
    outer = np.arange(fine.n_homes).reshape(-1, 4)[:, :3]
    signs = np.zeros_like(fine.across, dtype=np.int8)
    signs[outer, 1] = -stem
    signs[fine.across[outer, 1], fine.back[outer, 1]] = stem
    other = fine.across[outer, 0]
    signs[outer, 0] = stem * table * (-signs[other, 1])
    signs[other, fine.back[outer, 0]] = -signs[outer, 0]
    return signs


def recover(old, partial, target):
    """Missing comparisons are zero at both receivers. Peel the erased forest."""
    if not np.array_equal(partial[old.across, old.back], -partial):
        raise ValueError("Erase both records of a missing comparison")
    table = partial.copy()
    # Each side belongs to the two corner products with opposite signs.
    residual = target.copy()
    np.multiply.at(residual, old.homes, np.where(table == 0, 1, table))
    unknown = [set() for _ in range(old.n_corners)]
    for h, k in zip(*np.nonzero(table == 0), strict=True):
        unknown[old.homes[h, k]].add((h, k))
    queue = deque(i for i, sides in enumerate(unknown) if len(sides) == 1)
    while queue:
        v = queue.popleft()
        if not unknown[v]:
            continue
        h, k = unknown[v].pop()
        g, j = old.across[h, k], old.back[h, k]
        u = old.homes[g, j]
        table[h, k] = residual[v]
        table[g, j] = -residual[v]
        residual[u] *= table[g, j]
        residual[v] = 1
        unknown[u].remove((g, j))
        if len(unknown[u]) == 1:
            queue.append(u)
    if any(unknown):
        raise ValueError("An erased cycle leaves an ambiguity")
    if np.any(residual != 1):
        raise ValueError("Reports violate a corner vote")
    return table


def predict(fine, signs, previous):
    """Independent receiver update. Each home reads only its three senders."""
    sources, lanes = fine.across, fine.back
    total = previous.sum(axis=1)
    return signs[sources, lanes] * (2 * total[sources] - 3 * previous[sources, lanes])
