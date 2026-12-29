"""Certify two gain ratios by integer barriers on the installed Dirichlet graph."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu


HERE = Path(__file__).resolve().parent


def verify():
    read = run_path(str(HERE / "read.py"))
    sites, rows, outlets = run_path(str(HERE.parent / "read.py"))["graph"]()
    indices = {u: i for i, u in enumerate(sites)}
    neighbors = [[indices[v] for v in rows[u] if v in indices] for u in sites]
    entries = [(i, i, 3) for i in range(len(sites))]
    entries.extend((i, j, -1) for i, ns in enumerate(neighbors) for j in ns)
    i, j, value = zip(*entries)
    matrix = csc_matrix((value, (i, j)), shape=(len(sites), len(sites)))
    solve = splu(matrix.astype(float)).solve
    scale = 10**10

    def laplace(values):
        return [
            3 * values[k] - sum(values[j] for j in ns) for k, ns in enumerate(neighbors)
        ]

    # The numerical solves propose candidates. All certificates below use
    # Python integers. The parent graph check proves paths to the boundary.
    barrier = [round(8 * x) for x in solve(np.ones(len(sites)))]
    assert min(barrier) > 0 and min(laplace(barrier)) >= 1
    ratios = []
    for panel in read["masks"](outlets):
        target = [sum((u, k) in panel for k in range(3)) for u in sites]
        trial = [round(scale * x) for x in solve(np.array(target, dtype=float))]
        expected = [scale * b for b in target]
        error = max(abs(x - y) for x, y in zip(laplace(trial), expected, strict=True))
        low = [x - error * t for x, t in zip(trial, barrier, strict=True)]
        high = [x + error * t for x, t in zip(trial, barrier, strict=True)]
        assert all(
            lo <= b <= hi
            for lo, b, hi in zip(laplace(low), expected, laplace(high), strict=True)
        )
        src = [
            (F(low[indices[u]], scale), F(high[indices[u]], scale))
            for u in read["SOURCES"]
        ]
        ratios.append(read["normalized"](*src))
    a, b = ratios
    assert F("1.14574285") < a[0] <= a[1] < F("1.14574473")
    assert F("0.50504587") < b[0] <= b[1] < F("0.50504628")
    print("Certified Dirichlet ratios:", ratios)
    return ratios


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
