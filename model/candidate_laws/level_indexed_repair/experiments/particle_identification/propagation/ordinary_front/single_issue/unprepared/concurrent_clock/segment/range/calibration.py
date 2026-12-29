"""A verified large-dose radial forecast, with an all-hand error in actual payments."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
OUTLET = HERE.parents[6] / "families/face_returns/bounded_charge/outlet_fraction"
SCALE = 2**36


def certificate():
    sites, rows, _ = run_path(str(OUTLET / "read.py"))["graph"]()
    index = {u: i for i, u in enumerate(sites)}
    n = len(sites)
    near = np.array([[index.get(v, n) for v in rows[u]] for u in sites])
    source, side = np.where(near < n)
    adjacency = coo_matrix(
        (np.ones(len(source)), (source, near[source, side])), shape=(n, n)
    )
    solver = splu(3 * eye(n, format="csc") - adjacency.tocsc())

    def lap(x):
        extended = np.append(x, np.int64(0))
        return 3 * x - np.sum(extended[near], axis=1)

    barrier = np.rint(8 * solver.solve(np.ones(n))).astype(np.int64)
    assert 0 < min(barrier) and max(barrier) < 10**6 and min(lap(barrier)) >= 1
    columns = {}
    radii = {}
    tests = (1582, 1711, 1840, 1979)
    end = 3432
    for u in (*tests, end):
        rhs = np.zeros(n, dtype=np.int64)
        rhs[index[u]] = 1
        raw = np.rint(SCALE * solver.solve(rhs.astype(float))).astype(np.int64)
        assert max(abs(raw)) < 10 * SCALE
        err = int(max(abs(lap(raw) - SCALE * rhs)))
        radius = err * barrier
        assert (
            err < 64
            and np.all(lap(raw - radius) <= SCALE * rhs)
            and np.all(lap(raw + radius) >= SCALE * rhs)
        )
        columns[u] = np.append(raw, np.int64(0))
        radii[u] = np.append(radius, np.int64(0))

    def value(i, j):
        u = index[i]
        middle = int(columns[j][u])
        radius = int(radii[j][u])
        return F(middle - radius, SCALE), F(middle + radius, SCALE)

    def error(i, j):
        # Bound the one- or two-door remainder using each dipole at the
        # three payees. Complete turns cancel. The absent sink value is zero.
        low = (columns[i] - columns[j] - radii[i] - radii[j])[near]
        high = (columns[i] - columns[j] + radii[i] + radii[j])[near]
        upper = 2 * high - np.roll(low, 1, axis=1) - np.roll(low, 2, axis=1)
        lower = 2 * low - np.roll(high, 1, axis=1) - np.roll(high, 2, axis=1)
        per_site = np.max(np.maximum(upper, -lower), axis=1)
        assert np.all((0 <= per_site) & (per_site < 100 * SCALE))
        return F(sum(int(t) for t in per_site), 3 * SCALE)

    def spread(i, j):
        a, b = value(i, i)
        c, d = value(j, j)
        e, f = value(i, j)
        return a + c - 2 * f, b + d - 2 * e

    a, *_, c = tests
    lo, hi = spread(c, end)
    start = spread(a, end)
    gap = (lo - start[1], hi - start[0])
    assert gap[0] > 0
    discrepancy = error(c, end) + error(a, end) + error(a, c)
    dose = int(discrepancy // gap[0]) + 1
    assert dose * gap[0] > discrepancy
    for u in tests:
        print("Limit squared range to 3432", u, tuple(float(z) for z in spread(u, end)))
    print("Change from launch through contact three:", tuple(float(z) for z in gap))
    print("All-hand discrepancy in the squared-change numerator:", float(discrepancy))
    print("Sufficient integer dose for the outward range change:", dose)
    return dose, gap, discrepancy


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    certificate()
