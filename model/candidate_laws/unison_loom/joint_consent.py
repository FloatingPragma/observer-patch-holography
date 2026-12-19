"""Bounds on the first possible change of consent after a completed Loom record."""

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def deadlines(book, stock):
    """First lag not ruled out by the distinct partners needed for settlement.

    Entry i uses the observed end of write i. All later winners are free.
    A feasible matching is necessary, with no assertion of sufficiency.
    """
    t = book.T
    result = np.full(t+1, t, dtype=int)
    pending = set(range(t))
    origins = np.eye(book.n, dtype=bool)
    for lag in range(1, t+1):
        for a, b in book.pair:
            origins[a] = origins[b] = origins[a] | origins[b]
        # Never count paths in a fixed-width integer type.
        meet = origins.T @ origins
        for i in list(pending):
            row = stock[i]
            partners = meet[row == 0][:, row == 2]
            if not min(partners.shape) or i+lag > t:
                raise ValueError("inconsistent active loads")
            pairs = maximum_bipartite_matching(csr_matrix(partners))
            if np.count_nonzero(pairs >= 0) == min(partners.shape):
                result[i] = i+lag
                pending.remove(i)
        if not pending:
            break
    if pending or np.any(np.diff(result) < 0):
        raise ValueError("recorded completion violates the necessary bound")
    return result


def spectator(book, distance, extra=2):
    """First possible changed flag with all choices free in a local future.

    The neighbourhood may be enlarged by extra writes. Before the first
    changed flag, even one untouched minority load certifies continuation.
    """
    t = book.T
    first = np.full((t+1, book.n), t, dtype=int)
    diameter = int(distance.max())
    for w, row in enumerate(np.asarray(book.ends)[:-1], 1):
        zero, two = row == 0, row == 2
        diff = int(zero.sum())-int(two.sum())
        required = zero if diff < 0 else two if diff > 0 else zero | two
        radius = distance[:, required].max(axis=1)-extra
        for i in range(w-1, max(0, w-diameter-1), -1):
            # For longer lags the deadline is already no later than w.
            possible = radius <= w-i
            first[i, possible] = np.minimum(first[i, possible], w)
    return first


def witnesses(data, distance, stop, first, *, single=False, margin=2):
    """Find a central label k excluding both directions, or return zero.

    i,j are completed records at B. Check B_i to 0_k and 0_k to B_j.
    In single-prefix mode first must be the same at every home.
    """
    b = data["origin"]
    j = data["write"]
    i = j-data["age"]
    if (i < 1).any() or (j+distance[b, 0] > stop).any():
        raise ValueError("missing reset or return")
    k = np.arange(1, stop+1)[:, None]
    possible = (k > j-distance[0, b]+margin) & (k < i+distance[b, 0]-margin)
    if single:
        possible &= first[np.minimum(i, k), 0] > np.maximum(j, k)
    else:
        possible &= (first[i, b] > k) & (first[k, 0] > j)
    return np.where(possible.any(axis=0), possible.argmax(axis=0)+1, 0)
