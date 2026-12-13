"""One positive two-site term for a reversible strict write or one load tie."""

from collections import defaultdict
from functools import cache
from math import sqrt
from typing import NamedTuple

import numpy as np
from scipy.sparse import coo_matrix, diags

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ...dynamics import RATE as G, PHASE_DENOMINATOR

LOAD = (0, 1, 1, 1, 1, 1, 2)


class Link(NamedTuple):
    a: int
    b: int
    f: int | float
    collar: int = 0


@cache
def launch(a, b, f):
    """The unobserved coin is always |+>. Keep the two signed directions apart."""
    assert {a, b} == {0, 6}
    sums = defaultdict(float)
    terms = repair_terms(a, b, f)
    for x in terms:
        _, direction = x.collar
        assert x.flux == f + Q[x.left] - Q[a]
        sums[Link(x.left, x.right, x.flux, direction)] += float(x.amplitude) / sqrt(2)
    assert len(sums) == 2 and np.isclose(sum(v * v for v in sums.values()), 1)
    for x in terms:
        assert (
            abs(
                sums[Link(x.left, x.right, x.flux, x.collar[1])] / sqrt(2)
                - float(x.amplitude)
            )
            < 1e-14
        )
    return tuple(sums.items())


@cache
def contact(w):
    """One column of I-S. Off the incident two-planes the interaction vanishes."""
    a, b, f, c = w
    if abs(LOAD[a] - LOAD[b]) == 1:
        t = swap_term(a, b, f)
        z = Link(t.left, t.right, t.flux, c)
        return ((w, 1.0), (z, -1.0))
    if not c and {a, b} == {0, 6}:
        d = w
    elif c in (-2, 2) and {a, b} == {4, 5}:
        left = 6 if c == 2 else 0
        d = Link(left, 6 - left, f + Q[left] - Q[a])
    else:
        return ()
    # |d>-W|d> has squared norm two.
    diff = {d: 1.0}
    for z, x in launch(d.a, d.b, d.f):
        diff[z] = -x
    return tuple((z, x * diff[w]) for z, x in diff.items())


class Record(NamedTuple):
    tags: tuple
    field: tuple
    collars: tuple

    def exterior(self, edges):
        stock = [Q[t] for t in self.tags]
        for (i, j), x in zip(edges, self.field, strict=True):
            stock[i] -= x
            stock[j] += x
        return tuple(stock)

    def local(self, k, edge):
        i, j = edge
        return Link(self.tags[i], self.tags[j], self.field[k], self.collars[k])

    def replace(self, k, edge, z):
        i, j = edge
        t, f, c = map(list, self)
        t[i], t[j], f[k], c[k] = z
        return Record(tuple(t), tuple(f), tuple(c))


def column(w, edges):
    out = defaultdict(float)
    for k, e in enumerate(edges):
        for z, x in contact(w.local(k, e)):
            out[w.replace(k, e, z)] += x
    return out


def build(start, edges, radius=None):
    """BFS from the preparation. Retain every diagonal at a finite cut."""
    words = [start]
    index = {start: 0}
    distance = [0]
    entries = []
    ext = start.exterior(edges)
    for i, w in enumerate(words):
        assert w.exterior(edges) == ext
        for y, x in column(w, edges).items():
            if y not in index:
                if radius is not None and distance[i] >= radius:
                    continue
                distance.append(distance[i] + 1)
                index[y] = len(words)
                words.append(y)
            entries.append((index[y], i, G * x))
    n = len(words)
    rows, cols, val = zip(*entries, strict=True) if entries else ([], [], [])
    k = coo_matrix((val, (rows, cols)), shape=(n, n)).tocsr()
    assert (k - k.T).nnz == 0
    d = np.array([sum(f**2 for f in w.field) / PHASE_DENOMINATOR for w in words])
    return words, k, d, k + diags(d)
