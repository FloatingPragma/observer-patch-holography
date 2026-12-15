"""One v4 track per lower. A contact uses the simultaneous whole exchange once."""

from itertools import permutations
from operator import index

import numpy as np
from scipy.sparse import coo_matrix, diags, eye

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector


def product_contact(sectors, active):
    """Generator on a small product of tracks with a specified active matching."""
    costs = np.zeros(1)
    for sector in sectors:
        costs = np.add.outer(costs, sector.electric).ravel()
    h = np.diag(costs)
    for edge in active:
        perm = np.zeros(1, dtype=int)
        for sector in sectors:
            perm = (len(sector.words)*perm[:, None] + sector.swaps[edge]).ravel()
        rows = np.arange(len(perm))
        h[rows, rows] += RATE
        h[rows, perm] -= RATE
    return h


class Tracks:
    """One position per track. Each sharp placement uses distinct roots."""

    def __init__(self, length=5, fields=(-2, -1), centre=None):
        n = index(length)
        if n < 3 or n % 2 == 0:
            raise ValueError("Use odd arms with at least three stations")
        roots = range(2*n)
        biases = [fields[j % 2] for j in range(2*n-1)]
        if centre is not None:
            biases[n-1] = centre
        self.track = Sector([(j, j+1) for j in range(2*n-1)],
                            {j: 5 if j == 0 else 0 for j in roots}, biases)
        position = [w.index(5) for w in self.track.words]
        self.ids = tuple(permutations(roots, n))
        self.at = {key: i for i, key in enumerate(self.ids)}
        self.sites = np.array(position)[list(self.ids)]
        self.field = np.array(self.track.fluxes, dtype=int)[list(self.ids)]
        end = np.isin(self.sites, (0, n-1, n, 2*n-1)).sum(axis=1)
        self.electric = (self.field**2).sum(axis=(1, 2)) / PHASE_DENOMINATOR
        self.h = diags(self.electric + RATE*end, format="csr")
        for j in range(2*n-1):
            if j != n-1:
                self.h += RATE*(eye(len(self.ids), format="csr") - self.swap(j))

    def swap(self, j):
        moved = self.track.swaps[j][list(self.ids)]
        perm = [self.at[tuple(word)] for word in moved]
        rows = np.arange(len(perm))
        return coo_matrix((np.ones(len(rows)), (perm, rows)), shape=(len(rows),)*2).tocsr()

    def encode(self, lookup, odd):
        """Columns indexed by unlabelled occupied sites in the supplied order."""
        rows = np.arange(len(self.ids))
        cols = [lookup[tuple(w)] for w in np.sort(self.sites, axis=1)]
        signs = np.ones(len(rows))
        if odd:
            for i in range(self.sites.shape[1]):
                for j in range(i):
                    signs[self.sites[:, j] > self.sites[:, i]] *= -1
        weights = signs / np.sqrt(np.bincount(cols)[cols])
        return coo_matrix((weights, (rows, cols)), shape=(len(rows), len(lookup))).tocsr()

    def shift(self, j):
        """Keep exactly the terms carrying a single lower to the right."""
        left = np.any(self.sites == j, axis=1)
        right = np.any(self.sites == j+1, axis=1)
        return self.swap(j) @ diags((left & ~right).astype(float))
