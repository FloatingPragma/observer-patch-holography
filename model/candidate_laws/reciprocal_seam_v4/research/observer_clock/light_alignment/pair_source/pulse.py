"""Infer a static voltage from the local response to a single electric write."""

import json
from itertools import pairwise
from math import sqrt

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from . import loops, source as s

WIDTH = 128
DRAWS = 8


def inertia(matrix, order):
    """Count negative pivots by outward-rounded symmetric elimination."""
    n = len(order)
    if sorted(order) != list(range(n)) or (matrix-matrix.T).nnz:
        raise ValueError("Invalid symmetric elimination")
    permuted = matrix[order, :][:, order].tocoo()
    scale = 2**128
    rows = [{} for _ in range(n)]
    for i, j, x in zip(permuted.row, permuted.col, permuted.data, strict=True):
        if i <= j:
            rows[i][int(j)] = (int(x)*scale,)*2
    negative = 0
    for i, row in enumerate(rows):
        pivot = row.pop(i, (0, 0))
        if pivot[0] <= 0 <= pivot[1]:
            raise ValueError("Unresolved pivot")
        negative += int(pivot[1] < 0)
        terms = sorted(row.items())
        for pos, (j, a) in enumerate(terms):
            for k, b in terms[pos:]:
                # All bounds have the same denominator. It cancels once.
                products = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])
                lo, hi = min(products), max(products)
                x, y = rows[j].get(k, (0, 0))
                rows[j][k] = (x+min(-v//p for p in pivot for v in (lo, hi)),
                              y-min(v//p for p in pivot for v in (lo, hi)))
    return negative


def faces(chart):
    triples = [(i, f, sign) for f, column in enumerate(chart.curl)
               for i, sign in column.items()]
    rows, cols, signs = zip(*triples, strict=True)
    curl = csc_matrix((signs, (rows, cols)), shape=(len(chart.seams), chart.faces),
                      dtype=np.int64)
    return curl, np.array(chart.areas, float)


def certificate(chart, curl):
    """Bound the nonzero squared frequencies of the two inherited shears."""
    if loops.H != 1/3 or not all((6*a).denominator == 1 for a in chart.areas):
        raise ValueError("Different time step or area units")
    area6 = np.array([int(6*a) for a in chart.areas], dtype=np.int64)
    lap = (curl.T @ curl).tocsc()
    diag = lap.diagonal()
    if not ((diag > 0).all() and (abs(lap).sum(axis=1).A1 == 2*diag).all()
            and (lap.sum(axis=1).A1 == 0).all() and (diag <= area6).all()):
        raise ValueError("Unverified upper frequency")
    shifted = 2400*lap
    shifted.setdiag(2400*diag-9*area6)
    permutation = splu(shifted.astype(float), permc_spec="MMD_AT_PLUS_A").perm_c
    if inertia(shifted, np.argsort(permutation)) != 1:
        raise ValueError("Unverified lower frequency")
    return 3*sqrt(1.5)*(40/WIDTH)**DRAWS


def response(chart, curl, areas):
    """Average over the sum of independent uniform stop choices."""
    arms = [list(pairwise(path)) for path in s.ARM]
    paths = arms[0]+arms[1]
    polarity = np.array([1]*len(arms[0])+[-1]*len(arms[1]))
    sites = np.array([chart.index[min(a, b), max(a, b)] for a, b in paths])
    orient = np.array([1 if a < b else -1 for a, b in paths])
    field = np.zeros((len(chart.seams), len(paths)))
    field[sites, np.arange(len(paths))] = 3*orient*polarity
    flux = np.zeros((chart.faces, len(paths)))
    weights = np.array([1.])
    for _ in range(DRAWS):
        weights = np.convolve(weights, np.ones(WIDTH)/WIDTH)
    observed = np.zeros((len(paths), len(paths)))
    front = np.full_like(observed, -1, dtype=int)
    for count, weight in enumerate(weights):
        current = orient[:, None]*field[sites]
        observed += weight*current
        new = (abs(current) > 1e-12) & (front < 0)
        front[new] = count
        flux -= loops.H*(curl.T @ field)
        field += loops.H*(curl @ (flux/areas[:, None]))
    return dict(first=front[:9, 9:].tolist(), cross=observed[:9, 9:].tolist(),
                excess=((3-polarity*observed.diagonal())*3/s.UNIT).tolist())


def run():
    chart, _, _ = loops.geometry()
    curl, areas = faces(chart)
    bound = certificate(chart, curl)
    return dict(manifest_sha256=s.waves.step.PIN, window=DRAWS*(WIDTH-1),
                bias_bound=bound, **response(chart, curl, areas))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
