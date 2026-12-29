"""Enclose both transfer coefficients and the residual of any three-door opening."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
BONDS = ((3225, 3048), (3046, 2875))
SCALE = 10**12


def certify():
    sites, rows, _ = run_path(str(HERE.parents[3] / "outlet_fraction/read.py"))["graph"]()
    n = len(sites)
    index = {u: i for i, u in enumerate(sites)}
    near = [[index.get(v, n) for v in rows[u]] for u in sites]
    entries = [(i, i, 3) for i in range(n)]
    entries += [(i, j, -1) for i, row in enumerate(near) for j in row if j < n]
    row, col, values = zip(*entries)
    factor = splu(csc_matrix((values, (row, col)), shape=(n, n), dtype=float))

    def laplace(vec):
        p = [*vec, 0]
        return [3 * p[i] - sum(p[j] for j in nb) for i, nb in enumerate(near)]

    barrier = [round(8 * x) for x in factor.solve(np.ones(n))]
    assert min(barrier) > 0 and min(laplace(barrier)) >= 1
    result = {}
    for bond, other in zip(BONDS, reversed(BONDS), strict=True):
        a, b = bond
        rhs = [int(u == a) - int(u == b) for u in sites]
        trial = [round(x * SCALE) for x in factor.solve(np.array(rhs, dtype=float))]
        error = max(abs(x - SCALE * y) for x, y in zip(laplace(trial), rhs, strict=True))
        lo = [x - error * m for x, m in zip(trial, barrier, strict=True)]
        hi = [x + error * m for x, m in zip(trial, barrier, strict=True)]
        assert all(l <= SCALE * b <= h for l, b, h in zip(laplace(lo), rhs, laplace(hi), strict=True))
        lo.append(0)
        hi.append(0)
        total = 0
        for u, nb in zip(sites, near, strict=True):
            shift = [SCALE * (int((u, v) == bond) - int((v, u) == bond)) for v in rows[u]]
            low = [lo[v] + z for v, z in zip(nb, shift, strict=True)]
            high = [hi[v] + z for v, z in zip(nb, shift, strict=True)]
            extrema = []
            for k in range(3):
                i, j = (k + 1) % 3, (k + 2) % 3
                extrema.extend((2 * high[k] - low[i] - low[j], high[i] + high[j] - 2 * low[k]))
            total += max(extrema)
        i, j = (index[u] for u in other)
        coefficient = F(lo[i] - hi[j], SCALE), F(hi[i] - lo[j], SCALE)
        assert F("0.11333") < coefficient[0] <= coefficient[1] < F("0.11334")
        err = F(total, 3 * SCALE)
        assert err < (F("4.624") if bond == BONDS[0] else F("4.323"))
        result[bond] = coefficient, err
        if bond == BONDS[1]:
            for u, sign in zip(BONDS[0], (1, -1), strict=True):
                ix, bias = index[u], index[2388]
                low = F(lo[ix] + lo[bias], SCALE)
                high = F(hi[ix] + hi[bias], SCALE)
                assert min(128 * low * sign, 128 * high * sign) > err
                print("Bias at 2388 + source", u, "target coefficient", float(low), float(high))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the integer inequalities.")
    for bond, (coeff, err) in certify().items():
        print("Received at", bond, "reciprocal coefficient bounds", *map(float, coeff),
              "maximum comparison error", float(err))
