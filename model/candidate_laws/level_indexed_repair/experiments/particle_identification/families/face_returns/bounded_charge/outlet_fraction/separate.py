"""Enclose the two response coefficients by integer sub- and supersolutions."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

HERE = Path(__file__).resolve().parent


def enclose():
    sites, rows, outlets = run_path(str(HERE / "read.py"))["graph"]()
    marked = set(outlets[::2])
    index = {u: i for i, u in enumerate(sites)}
    neighbors = [[index[v] for v in rows[u] if v in rows] for u in sites]
    b = [sum((u, k) in marked for k in range(3)) for u in sites]
    entries = [(i, i, 3) for i in range(len(sites))] + [
        (i, j, -1) for i, row in enumerate(neighbors) for j in row
    ]
    row, col, val = zip(*entries)
    matrix = coo_matrix((val, (row, col)), shape=(len(sites), len(sites))).tocsc()
    denominator = 10**9
    # Floating point proposes a pair of barriers; the proof below uses only
    # their rounded integer values and the verified outlet graph.
    h = [round(float(x) * denominator) for x in spsolve(matrix, b)]
    t = [round(float(x) * 8) for x in spsolve(matrix, np.ones(len(sites)))]

    def laplace(vector):
        return [
            3 * vector[i] - sum(vector[j] for j in ns) for i, ns in enumerate(neighbors)
        ]

    residual = max(abs(x - denominator * y) for x, y in zip(laplace(h), b, strict=True))
    assert min(t) > 0 and min(laplace(t)) >= 1
    low = [x - residual * y for x, y in zip(h, t, strict=True)]
    high = [x + residual * y for x, y in zip(h, t, strict=True)]
    assert all(
        left <= denominator * y <= right
        for left, y, right in zip(laplace(low), b, laplace(high), strict=True)
    )
    bounds = [
        (F(low[index[u]], denominator), F(high[index[u]], denominator))
        for u in (639, 5929)
    ]
    assert F("0.3901") < bounds[0][0] <= bounds[0][1] < F("0.3903")
    assert F("0.4469") < bounds[1][0] <= bounds[1][1] < F("0.4472")
    error = 2 * len(sites) // 3
    assert 163840 * bounds[0][1] + error < 68500 < 163840 * bounds[1][0] - error
    for u, (lo, hi) in zip((639, 5929), bounds, strict=True):
        print(u, "certified graph interval:", lo, hi)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    enclose()
