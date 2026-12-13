"""Independent address evolution, sign prices and two-site translation on finite supports."""

from math import sqrt

import numpy as np


A = (1 - 1j) / 2
B = (1 + 1j) / 2


def vector(weights, size, origin):
    v = np.zeros((size, size), complex)
    for (x, y), a in weights.items():
        if not 0 <= x + origin < y + origin < size:
            raise ValueError("Pair outside preparation path")
        v[x + origin, y + origin] = a
    return v / np.linalg.norm(v)


def single_gate(v, j, dagger=False):
    """Rotate just one vacancy--single contact. Equal loads do nothing."""
    a, b = (B, A) if dagger else (A, B)
    w = v.copy()
    for x, y in ((j, j + 1), (j + 1, j)):
        w[:j, x] = a * v[:j, x] + b * v[:j, y]
        w[x, j + 2 :] = a * v[x, j + 2 :] + b * v[y, j + 2 :]
    return w


def layer(v, edges, free=False):
    """Apply all disjoint comparisons. The control adds the free fermion phase."""
    w = v.copy()
    for j in edges:
        for x, y in ((j, j + 1), (j + 1, j)):
            w[:j, x] = A * v[:j, x] + B * v[:j, y]
            w[x, j + 2 :] = A * v[x, j + 2 :] + B * v[y, j + 2 :]
        if free:
            w[j, j + 1] *= -1j
        # A second gate can act on the other occupied position in the
        # same word. Commit this gate before the next disjoint operation.
        v = w.copy()
    return w


def price(v, origin):
    """Even and odd signs on fresh triples, including crossing the support."""
    if np.any(v[:2]) or np.any(v[:, -2:]):
        raise ValueError("Need two spare places at each boundary")

    def difference(x, j):
        d = x[:j, j] - x[:j, j + 1]
        e = x[j, j + 2 :] - x[j + 1, j + 2 :]
        return np.vdot(d, d).real + np.vdot(e, e).real

    totals = [0.0, 0.0]
    for j in range(len(v) - 2):
        s = (j - origin) % 2
        rotated = single_gate(v, j, dagger=bool(s))
        totals[s] += difference(v, j) + 2 * difference(rotated, j + 1)
    return np.asarray(totals)


def comparison(v, origin):
    signs = price(v, origin)
    shift = float(np.vdot(v[2:, 2:], v[:-2, :-2]).real)
    y = 1 - sqrt(max(0, (1 + shift) / 2))
    floor = 8 * y / (2 + sqrt(4 - 2 * y))
    return dict(
        even=signs[0],
        odd=signs[1],
        mean=signs.mean(),
        shift=shift,
        separated_min=floor,
        margin=floor - signs.mean(),
    )
