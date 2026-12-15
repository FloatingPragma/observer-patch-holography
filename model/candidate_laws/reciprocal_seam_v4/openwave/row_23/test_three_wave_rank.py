"""First-sweep defect on the 18 unnormalized ordered waves.

All entries are Gaussian rationals. Every denominator used below is a unit
after i -> 256 modulo 65537. A nonzero reduced minor is nonzero over C.
Ranks over the prime field give lower bounds only, independent of conditioning.
"""

from functools import cache
from itertools import product

import numpy as np

from .three_wave import ORDERS, TRAIN, X


P, IM = 65537, 256


def div(a, b):
    return a * pow(b, -1, P) % P


STAY, HOP = div(1 - IM, 2), div(1 + IM, 2)


def spin(x, site):
    u = div(2 * x * x - 1 + 2 * IM * x, 2 * x * x + 2 * x + 1)
    z = div(2 * x * x - 1 + 2 * IM * x, 2 * x * x - 1 - 2 * IM * x)
    return (u if site % 2 else 1) * pow(z, site // 2 - 5, P) % P


def matrix(phase):
    eigen = 1
    for x in X:
        eigen = eigen * div(2 * x * x - IM, 2 * x * x + IM) % P

    @cache
    def row(t, pos):
        # Track 3 first, then the indistinguishable 2s. Follow the local
        # alternatives backwards, B and then A, including 22 and 23 contacts.
        if t == 0:
            a, b, c = sorted(pos)
            assert 0 <= a < b < c < 24
            r = np.zeros((6, 3), dtype=np.int64)
            for k, (i, j, h) in enumerate(ORDERS):
                r[k, (a, b, c).index(pos[0])] = (
                    spin(X[i], a) * spin(X[j], b) * spin(X[h], c) % P
                )
            return r.ravel()
        edges = tuple(x - (x + 1 - t) % 2 for x in pos)
        bonds = sorted(set(edges))
        ans = np.zeros(18, dtype=np.int64)
        for choices in product((False, True), repeat=len(bonds)):
            swaps = dict(zip(bonds, choices, strict=True))
            before = tuple(
                2 * e + 1 - x if swaps[e] else x
                for x, e in zip(pos, edges, strict=True)
            )
            w = STAY ** choices.count(False) * HOP ** choices.count(True)
            ans += (w % P) * row(t - 1, before)
        if phase == "triple":
            return ans * (-1 if t == 1 and max(pos) - min(pos) == 2 else 1) % P
        return ans * phase ** (3 - len(bonds)) % P

    rows = []
    for triple in TRAIN:
        for k in range(3):
            pos = (triple[k],) + triple[:k] + triple[k + 1 :]
            rows.append((row(2, pos) - eigen * row(0, pos)) % P)
    return np.array(rows).reshape(-1, 3, 18)


def rank(blocks):
    a = blocks.reshape(-1, blocks.shape[-1]).copy()
    n = 0
    for col in a.T:
        ix = np.flatnonzero(col[n:])
        if len(ix):
            pivot = n + ix[0]
            line = a[pivot] * pow(int(col[pivot]), -1, P) % P
            a[pivot] = a[n]
            a[n] = line
            a[n + 1 :] = (a[n + 1 :] - col[n + 1 :, None] * line) % P
            n += 1
    return n


def test_local_rank():
    assert (IM**2 + 1) % P == 0
    assert all(P % k for k in range(2, 257))
    assert tuple(X) == (4, 1, -2) and ORDERS[0] == (0, 1, 2)
    taps = [(8, 9, 10), (8, 9, 11), (8, 9, 12), (8, 10, 11), (8, 11, 12), (9, 10, 11)]
    rows = [TRAIN.index(t) for t in taps]
    native, control = matrix(1), matrix(-1)
    # Three order readings per triple. Fewer than five (six) cannot
    # reach rank 15 (17) on this terminal instrument in one sweep.
    assert rank(native) == rank(native[rows[:5], :, 3:]) == 15
    assert rank(control) == rank(control[rows]) == 17
    assert rank(matrix("triple")[rows]) == 18
