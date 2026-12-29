"""A priori, all-hand error on a three-door boundary injection.

Every working stock must finish at its opening value. Write b for the
number of selected boundary doors at each payer, and fund it L b. Debits/3
are T, and sent[u,k]=T[u]+eps[u,k]. Local balance gives
A T = L b + incoming eps, A=3I-adjacency. Terminal potential is zero.
For p solving A p = e_v - e_c, reciprocity gives
(T[v]-T[c])-L(h[v]-h[c]) = sum eps[u,k] p[dest(u,k)], with A h=b.
All complete turns cancel exactly. For a one-door remainder the local
error is p[chosen]-mean(p[three targets]); for two it is the negative
of that expression at the omitted door. Summing the largest absolute
local contribution bounds every initial hand and legal service order.
"""

from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu


HERE = Path(__file__).resolve().parent
OUTLET = HERE.parents[2] / "outlet_fraction"
CENTER = 3048
NEIGHBOURS = (3225, 3227, 2877)
SCALE = 10**12
L = 8192


def certify(net_crossings=False):
    sites, rows, outlets = run_path(str(OUTLET / "read.py"))["graph"]()
    masks = run_path(str(OUTLET / "two_meters/read.py"))["masks"](outlets)
    assert set(rows[CENTER]) == set(NEIGHBOURS)
    indices = {u: i for i, u in enumerate(sites)}
    n = len(sites)
    targets = [[indices.get(v, n) for v in rows[u]] for u in sites]
    entries = [(i, i, 3) for i in range(n)]
    entries += [(i, j, -1) for i, row in enumerate(targets) for j in row if j < n]
    i, j, val = zip(*entries)
    factor = splu(csc_matrix((val, (i, j)), shape=(n, n), dtype=float))

    def laplace(values):
        p = [*values, 0]
        return [3 * p[i] - sum(p[j] for j in row) for i, row in enumerate(targets)]

    def proposal(b, scale):
        return [round(float(x) * scale) for x in factor.solve(np.array(b, dtype=float))]

    barrier = proposal([1] * n, 8)
    assert min(barrier) > 0 and min(laplace(barrier)) >= 1

    def enclose(b):
        # All graph, residual and order checks use Python integers. The
        # original graph reader verifies reciprocal edges and outlet access.
        guess = proposal(b, SCALE)
        rhs = [SCALE * z for z in b]
        error = max(abs(x - y) for x, y in zip(laplace(guess), rhs, strict=True))
        lo = [x - error * y for x, y in zip(guess, barrier, strict=True)]
        hi = [x + error * y for x, y in zip(guess, barrier, strict=True)]
        assert all(
            a <= y <= c for a, y, c in zip(laplace(lo), rhs, laplace(hi), strict=True)
        )
        return [*lo, 0], [*hi, 0]

    def edge_error(v):
        charge = [int(u == v) - int(u == CENTER) for u in sites]
        lo, hi = enclose(charge)
        # Each expression below is three times a centered potential. The
        # last entry in each array is the common grounded boundary value.
        total = 0
        for idx, row in enumerate(targets):
            # The signed number of actual v→CENTER crossings, net of returns,
            # adds eps[v,to CENTER] - eps[CENTER,to v] to the T contrast.
            # Keep both residues correlated with their own local error.
            shifts = [0, 0, 0]
            if net_crossings and idx in (indices[v], indices[CENTER]):
                other = CENTER if idx == indices[v] else v
                shifts[row.index(indices[other])] = SCALE if other == CENTER else -SCALE
            largest = 0
            for k in range(3):
                next_side, last_side = (k + 1) % 3, (k + 2) % 3
                a, b, c = row[k], row[next_side], row[last_side]
                offset = 2 * shifts[k] - shifts[next_side] - shifts[last_side]
                largest = max(
                    largest,
                    2 * hi[a] - lo[b] - lo[c] + offset,
                    hi[b] + hi[c] - 2 * lo[a] - offset,
                )
            total += largest
        return F(total, 3 * SCALE)

    errors = {v: edge_error(v) for v in NEIGHBOURS}
    predictions = {}
    for name, mask in zip(("alternating", "contiguous"), masks, strict=True):
        lo, hi = enclose([sum((u, k) in mask for k in range(3)) for u in sites])
        for v in NEIGHBOURS:
            i, j = indices[v], indices[CENTER]
            diff = (F(lo[i] - hi[j], SCALE), F(hi[i] - lo[j], SCALE))
            band = (L * diff[0] - errors[v], L * diff[1] + errors[v])
            predictions[name, v] = (diff, band)
    return errors, predictions


def upward(value, digits=6):
    s = 10**digits
    return f"{ceil(value * s) / s:.{digits}f}"


def outward(lo, hi, digits=6):
    s = 10**digits
    return f"[{floor(lo * s) / s:.{digits}f}, {ceil(hi * s) / s:.{digits}f}]"


if __name__ == "__main__":
    assert __debug__
    for net in (False, True):
        errors, predictions = certify(net_crossings=net)
        for (name, v), (diff, band) in predictions.items():
            sign = 1 if v == 3227 or (v == 3225 and name == "alternating") else -1
            assert min(x * sign for x in band) > 0
            minimum = 1 + floor(errors[v] / min(abs(x) for x in diff))
            assert minimum <= L
            observable = "net crossings" if net else "T difference"
            print(
                f"{name:11} {v}−{CENTER}: potential {outward(*diff, 9)}; "
                f"hand error ≤{upward(errors[v])}; {observable} {outward(*band)}; "
                f"sufficient dose {minimum}"
            )
