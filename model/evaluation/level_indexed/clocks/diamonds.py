"""An internal test of one proposed event population for a count clock."""

from itertools import combinations
from math import isqrt

import numpy as np

from .books import dependencies


def intervals(books, source, i):
    """Count open intervals between credits of i in the pooled journal order.

    Label each event by the latest local credit in its inclusive past and
    the earliest one in its inclusive future. The two sentinels stand for
    no such credit. Returned matrices count all entries and credits only.
    """
    tips = [k for k, (_, s) in enumerate(books[i]) if s < 0]
    n = len(tips)
    offsets = np.cumsum([0] + list(map(len, books))).tolist()
    size = offsets[-1]
    past, future = [0]*size, [n+1]*size
    for rank, k in enumerate(tips, 1):
        a = offsets[i]+k
        past[a] = future[a] = rank

    edges = []
    for j, k in dependencies(books, source).static_order():
        v = offsets[j]+k
        if k:
            edges.append((v-1, v))
        if (j, k) in source:
            p, q = source[j, k]
            edges.append((offsets[p]+q, v))
    for a, b in edges:
        past[b] = max(past[b], past[a])
    for a, b in reversed(edges):
        future[a] = min(future[a], future[b])

    def count(indices):
        hist = np.bincount(indices, minlength=(n+2)**2).reshape(n+2, n+2)
        closed = hist[::-1].cumsum(axis=0)[::-1].cumsum(axis=1)
        # Only the strict upper triangle is used. Both tips are credits.
        return np.triu(closed[1:-1, 1:-1]-2, k=1)

    index = np.array(past)*(n+2)+np.array(future)
    credits = [s < 0 for row in books for _, s in row]
    return count(index), count(index[credits])


UNIT = 10**6


def brackets(values):
    """Mass at each exact pair of enclosing tips from open interval sums."""
    def at(i, j):
        return int(values[i, j]) if i < j else 0

    return {(i, j): at(i, j)-at(i+1, j)-at(i, j-1)+at(i+1, j-1)
            for i, j in combinations(range(len(values)), 2)}


def root(n):
    """Lower endpoint in millionths. The next integer is a strict upper bound."""
    return isqrt(isqrt(int(n)*UNIT**4))


def bounds(whole, parts):
    """Conservative bounds on duration error and weight contrast."""
    s = sum(root(x) for x in parts)
    t = root(whole)+1
    error = max(0, UNIT*(s-t)//(s+t))
    mass = sum(map(int, parts))
    # Subtract the pure fourth powers. All mixed terms increase in each weight.
    contrast = (s**4 - mass*UNIT**4)//((int(whole)-mass)*UNIT**4)
    return error, contrast


def scan(counts):
    """Test every start and every equal half span of at least three credits."""
    n = len(counts)
    roots = np.array([root(k) for k in range(int(counts.max())+1)], dtype=np.int64)
    examined = excluded = 0
    for gap in range(3, (n-1)//2+1):
        small = roots[counts.diagonal(gap)]
        whole = roots[counts.diagonal(2*gap)]
        # A strict lower sum above the upper whole excludes the exact clock.
        excluded += int(np.count_nonzero(small[:-gap] + small[gap:] > whole+1))
        examined += len(whole)
    return examined, excluded
