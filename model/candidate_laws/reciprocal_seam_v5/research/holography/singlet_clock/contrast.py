"""What a signed ensemble of sharp colour names measures on six positive sites."""

from collections import Counter
from itertools import permutations

import numpy as np
from sympy import Matrix

PATTERNS = {(2, 2, 2): 1, (3, 2, 1): -2, (4, 2, 0): -1, (3, 3, 0): 1, (4, 1, 1): 1}


def words(shape):
    return sorted(set(permutations(tuple(i for i, count in enumerate(shape, 1)
                                         for _ in range(count)))))


def determinant(a):
    if len(set(a)) != 3:
        return 0
    return (-1)**sum(x > y for i, x in enumerate(a) for y in a[i+1:])


def rank_lower(data):
    """An invertible minor modulo 101 stays invertible over the rationals."""
    prime = 101
    a = np.array(data, dtype=np.int64)
    r = 0
    for j in range(a.shape[1]):
        hits = np.flatnonzero(a[r:, j] % prime)
        if len(hits):
            i = r+hits[0]
            a[[r, i]] = a[[i, r]]
            a[r] = a[r]*pow(int(a[r, j]), -1, prime) % prime
            a[r+1:] = (a[r+1:]-a[r+1:, j:j+1]*a[r]) % prime
            r += 1
    return r


def kernel():
    # The diagonal torus forces weight 222. The two raising maps on
    # these words give a necessary condition on any invariant vector.
    basis = words((2, 2, 2))
    rows = {}
    for j, a in enumerate(basis):
        for i, x in enumerate(a):
            if x > 1:
                image = a[:i]+(x-1,)+a[i+1:]
                rows.setdefault(image, [0]*len(basis))[j] = 1
    assert rank_lower(list(rows.values())) == 85
    cols = []
    for group in permutations(range(6)):
        v = [determinant([a[k] for k in group[:3]]) *
             determinant([a[k] for k in group[3:]]) for a in basis]
        if rank_lower(cols+[v]) > len(cols):
            cols.append(v)
        if len(cols) == 5:
            break
    frame = Matrix(cols).T
    assert frame.shape == (90, 5)
    return basis, frame*(frame.T*frame).inv()*frame.T


def cycles(perm):
    seen = set()
    sizes = []
    for i in perm:
        if i not in seen:
            size = 0
            while i not in seen:
                seen.add(i)
                size += 1
                i = perm[i]
            sizes.append(size)
    return tuple(sorted(sizes))


def fixed(sizes):
    """Character of the signed sum from words constant on each cycle."""
    counts = Counter({(0, 0, 0): 1})
    for k in sizes:
        nxt = Counter()
        for a, times in counts.items():
            for i in range(3):
                key = tuple(x+k*(i == j) for j, x in enumerate(a))
                nxt[key] += times
        counts = nxt
    return sum(s*counts[a] for a, s in PATTERNS.items())


def weights():
    return [s*len(words(a)) for a, s in PATTERNS.items()]


def certificate():
    basis, projection = kernel()
    locations = {a: i for i, a in enumerate(basis)}
    for perm in permutations(range(6)):
        trace = sum(projection[i, locations[tuple(a[k] for k in perm)]]
                    for i, a in enumerate(basis))
        assert trace == fixed(cycles(perm))
    return weights()
