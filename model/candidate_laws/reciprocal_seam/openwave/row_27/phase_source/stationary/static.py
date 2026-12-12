"""Exact finite test for an instantaneous passive c2 response confined to the source."""

from itertools import combinations
from math import comb, gcd, lcm
from functools import reduce
import json

import numpy as np
from sympy import Matrix

from .measure import Survey, OWNERS, require, neighbours


def columns(s, stations, patch, depth):
    # Coefficients [z^n] of the inverse on replacing z by 45 z.
    # Unit-area stations, whole enrolled geometry.
    result = []
    for station in stations:
        g = s.dual
        require(g.degree(station) == 6 and station not in patch, "Outside ports")
        previous = {}
        now = {station: 1}
        out = []
        for _ in range(depth + 1):
            out.append([now.get(f, 0) for f in patch])
            support = set(now).union(*(g[f] for f in now))
            later = {}
            for f in support:
                y = now.get(f, 0)
                later[f] = (
                    90 * y
                    - 45**2 * previous.get(f, 0)
                    - (30 // g.degree(f)) * sum(y - now.get(i, 0) for i in g[f])
                )
            previous, now = now, later
        result.append(out)
    return np.array(result, dtype=object).transpose(0, 2, 1)


def design(depth=16):
    s = Survey(4)
    patch = sorted(set().union(*(s.faces[u] for u in OWNERS)))
    require(patch == [0, 1, 2, 153, 289, 425], "Patch")
    edges = [(a, b) for a, b in combinations(patch, 2) if b in s.dual[a]]
    require(len(edges) == 10, "Internal bonds")
    tx = 9
    rx = [429, *neighbours(s, 429)]
    values = columns(s, [tx, *rx], patch, depth)
    labels = []
    rows = []
    for j, port in enumerate(rx, 1):
        x = values[0]
        y = values[j]

        def series(u, v, p, skip):
            poly = [comb(p, k) * (-45) ** k for k in range(p + 1)]
            prod = np.convolve(np.convolve(u, v), np.array(poly, dtype=object))
            return [0] * skip + prod[: depth + 1 - skip].tolist()

        area = [series(u, v, 4, 0) for u, v in zip(x, y)]

        def bond(a, b, p, skip):
            k = patch.index(a)
            bidx = patch.index(b)
            return series(x[k] - x[bidx], y[k] - y[bidx], p, skip)

        edge = [bond(a, b, 2, 1) for a, b in edges]
        source = bond(0, 289, 0, 2)
        for n, row in enumerate(zip(*area, *edge, source)):
            if any(row):
                labels.append((port, n))
                rows.append(row)
    order = sorted(range(len(labels)), key=lambda i: labels[i][::-1])
    return patch, edges, [labels[i] for i in order], Matrix([rows[i] for i in order])


def witness(labels, M):
    # The first independent measurement rows already decide the question.
    picks = M.T.rref()[1]
    base = M[list(picks), :]
    w = next(z for z in base[:, :-1].T.nullspace() if (z.T * base[:, -1])[0])
    factors = [int(q.q) for q in w]
    v = [int(y) for y in w * lcm(*factors)]
    f = reduce(gcd, v)
    v = [y // f for y in v]
    product = list(Matrix([v]) * base)
    require(
        not any(product[:-1]) and product[-1] != 0,
        "Static calibration mimics the response",
    )
    return dict(
        rank=len(M[:, :-1].T.rref()[1]),
        rank_with_target=len(picks),
        rows=[[labels[i][0], labels[i][1], w] for i, w in zip(picks, v) if w],
        response=int(product[-1]),
    )


def certificates():
    patch, edges, labels, M = design()
    require(M[:, len(patch) + edges.index((1, 2))].is_zero_matrix, "Reflection")
    return dict(
        patch=patch,
        bonds=edges,
        early=witness(labels, M),
        late=witness(labels[::-1], M[::-1, :]),
    )


if __name__ == "__main__":
    print(json.dumps(certificates(), indent=2))
