"""Read Hinge reversals from later arrivals. See REVERSALS.md for the domain."""

import numpy as np

from . import law


def incident_counts(words, t):
    """One exact incoming integer per cell at a positive multiple of four."""
    if not isinstance(t, (int, np.integer)) or t <= 0 or t % 4:
        raise ValueError("Use a positive multiple of four after release")
    words = np.asarray(words)
    if words.dtype.kind != "i":
        raise TypeError("Use signed integer arrivals")
    counts = (words % 4 + 1) % 4
    if np.any(counts == 3):
        raise ValueError("A tree cannot reverse all three sides of a cell")
    return counts


def counts_from_means(means, t):
    """Decode normalized means as stored by run.py at round 4 or 8."""
    if not isinstance(t, (int, np.integer)) or t not in (4, 8):
        raise ValueError("Use the normalized snapshot at round 4 or 8")
    scaled = np.asarray(means, dtype=np.float64) * 3 ** (int(t) + 1)
    sums = np.rint(scaled)
    if (
        not np.all(np.isfinite(scaled))
        or np.any(abs(sums) > 3 * 5 ** (int(t) + 1))
        or np.any(abs(scaled - sums) == 0.5)
    ):
        raise ValueError("Invalid or ambiguous sum of three words")
    # Three copies of q sum to -q modulo four.
    return incident_counts(-sums.astype(np.int64), t)


def eligible_links(screen, root=0, rank=None):
    """The two cells facing each link of the supplied corner tree."""
    parent, _ = law.tree(screen, root=root, rank=rank)
    children = np.flatnonzero(parent >= 0)
    h, k = screen.slot(children, parent[children])
    return np.column_stack((h, screen.across[h, k]))


def components(size, links):
    """Yield (ordered cells, closed) for paths and cycles of eligible links."""
    neighbors = [[] for _ in range(size)]
    for i, j in links:
        if not (0 <= i < size and 0 <= j < size) or i == j or j in neighbors[i]:
            raise ValueError("Expected distinct undirected links between cells")
        neighbors[i].append(j)
        neighbors[j].append(i)
        if len(neighbors[i]) > 2 or len(neighbors[j]) > 2:
            raise ValueError("A corner tree permits at most two links per cell")

    seen = set()
    # Start paths at a leaf. Every remaining component is a cycle.
    for closed in (False, True):
        for start, sides in enumerate(neighbors):
            if start in seen or (not closed and len(sides) == 2):
                continue
            path = []
            cell = start
            while cell is not None:
                seen.add(cell)
                path.append(cell)
                cell = next((j for j in neighbors[cell] if j not in seen), None)
            yield path, closed


def reversed_links(counts, links):
    """Recover undirected link pairs when every cycle is odd.

    counts is indexed by cell. links depends only on the screen and tree.
    Refuse the whole even-cycle domain, including cases with a unique answer.
    """
    counts = np.asarray(counts)
    if counts.ndim != 1 or counts.dtype.kind not in "iu" or np.any((counts < 0) | (counts > 2)):
        raise ValueError("Expected one count from zero to two per cell")
    found = set()
    for cells, closed in components(len(counts), links):
        if closed and len(cells) % 2 == 0:
            raise ValueError("An even cycle can hide the location of reversals")
        previous = 0
        if closed:
            twice = sum((-1) ** k * int(counts[i]) for k, i in enumerate(cells))
            if twice not in (0, 2):
                raise ValueError("Counts disagree around the cycle")
            previous = twice // 2
        for k, i in enumerate(cells):
            bit = int(counts[i]) - previous
            if bit not in (0, 1) or (bit and not closed and k == len(cells) - 1):
                raise ValueError("Counts disagree on a shared link")
            if bit:
                j = cells[(k + 1) % len(cells)]
                found.add(tuple(sorted((int(i), int(j)))))
            previous = bit
    return found
