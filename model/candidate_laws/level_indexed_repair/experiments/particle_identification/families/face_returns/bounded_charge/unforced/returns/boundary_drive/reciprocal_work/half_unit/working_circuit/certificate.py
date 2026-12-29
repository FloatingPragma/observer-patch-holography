"""Construct an exact positive half account from certified bounds on a linear system."""

from functools import reduce
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import struct

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
SCALE = 10**20
BETA = 10**9
INVERSE = 10**8
CENTRAL = {3225, 3048, 3046, 2875, 2388, 3227, 2877}
TARGET = 6259


def histograms(sites, exits):
    index = {u: i for i, u in enumerate(sites)}
    unique = []
    for file in ("books", "biased", "after_collection/books"):
        b = json.loads(gzip.decompress((HERE.parents[1] / (file + ".json.gz")).read_bytes()))
        if "gates" in b:
            assert b["sites"] == sites
            arms = [a for g in b["gates"].values() for a in g["panel"].values()]
        else:
            arms = [a for stages in b.values() for a in stages]
        assert len(arms) == {"books": 36, "biased": 16, "after_collection/books": 20}[file]
        for a in arms:
            paid = bytes.fromhex(a["paid"])
            assert len(paid) == 12 * len(sites)
            row = tuple(struct.unpack_from("<I", paid, 12 * index[u] + 4 * k)[0] for u, k in exits)
            if sum(row) and row not in unique:
                unique.append(row)
    assert len(unique) == 34
    return unique


def span(rows, selected):
    basis = {}

    def remainder(v):
        v = list(v)
        for k in sorted(basis):
            if v[k]:
                b = basis[k]
                v = [b[k] * x - v[k] * y for x, y in zip(v, b, strict=True)]
                g = reduce(gcd, v)
                if g:
                    v = [x // g for x in v]
        return v

    for i in selected:
        v = remainder(rows[i])
        assert any(v)
        basis[next(k for k, x in enumerate(v) if x)] = v
    assert len(basis) == 26 and all(not any(remainder(row)) for row in rows)


def certify():
    sites, rows, exits = run_path(str(HERE.parents[5] / "outlet_fraction/read.py"))["graph"]()
    candidate = json.loads((HERE / "half_opening.json").read_text())
    beta, columns, selected = (candidate[k] for k in ("beta", "piv", "meters"))
    hist = histograms(sites, exits)
    span(hist, selected)
    assert len(beta) == len(exits) == 430 and min(beta) >= BETA // 25
    assert len(set(columns)) == len(columns) == 36 and all(0 <= j < len(exits) for j in columns)
    central = CENTRAL | {v for u in CENTRAL for v in rows[u]}
    boundary = sorted(u for u in central if any(v not in central for v in rows[u]))
    reachable = set(boundary)
    while len(reachable) < len(central):
        new = central & {v for u in reachable for v in rows[u]}
        assert new - reachable
        reachable |= new
    assert len(central) == 17 and len(boundary) == 9
    index = {u: i for i, u in enumerate(sites)}
    n = len(sites)
    near = [[index.get(v, n) for v in rows[u]] for u in sites]
    entries = [(i, i, 3) for i in range(n)]
    entries += [(i, j, -1) for i, nb in enumerate(near) for j in nb if j < n]
    i, j, values = zip(*entries)
    factor = splu(csc_matrix((values, (i, j)), shape=(n, n), dtype=float))

    def laplace(v):
        w = [*v, 0]
        return [3 * w[i] - sum(w[j] for j in nb) for i, nb in enumerate(near)]

    barrier = [round(8 * v) for v in factor.solve(np.ones(n))]
    assert min(barrier) > 0 and min(laplace(barrier)) >= 1
    envelope = max(barrier[index[u]] for u, _ in exits)
    centres, errors, wanted = [], [], []
    for u in [*boundary, TARGET]:
        rhs = [0] * n
        rhs[index[u]] = SCALE
        trial = [0] * n
        for _ in range(3):
            r = [a - b for a, b in zip(rhs, laplace(trial), strict=True)]
            delta = factor.solve(np.array(r, dtype=float))
            trial = [p + round(v) for p, v in zip(trial, delta, strict=True)]
        error = max(abs(a - b) for a, b in zip(rhs, laplace(trial), strict=True))
        centres.append([trial[index[payer]] for payer, _ in exits])
        errors.append(error * envelope)
        wanted.append(SCALE // 2 if u == TARGET else SCALE)
    for i in selected:
        row = hist[i]
        total = sum(row)
        centres.append([(2 * SCALE * v + total) // (2 * total) for v in row])
        errors.append(1)
        wanted.append(SCALE)
    # Each true coefficient lies in [centre - error, centre + error] / SCALE.
    m = len(centres)
    block = [[row[j] for j in columns] for row in centres]
    inverse = np.linalg.inv(np.array(block, dtype=float) / SCALE)
    approx = [[round(v * INVERSE) for v in row] for row in inverse]
    residual = [target * BETA - sum(v * b for v, b in zip(row, beta, strict=True))
                for target, row in zip(wanted, centres, strict=True)]
    defect = correction = 0
    for i, row in enumerate(approx):
        rounding = sum(abs(v) * e for v, e in zip(row, errors, strict=True))
        offsets = [abs((INVERSE * SCALE if i == j else 0) -
                       sum(row[k] * block[k][j] for k in range(m))) for j in range(m)]
        defect = max(defect, sum(offsets) + m * rounding)
        correction = max(correction, abs(sum(v * q for v, q in zip(row, residual, strict=True)))
                         + rounding * sum(beta))
    # ||I - R M_selected||∞ < 1/2 and ||R (wanted - M beta)||∞ < 10^-7.
    assert 2 * defect < INVERSE * SCALE
    assert 10**7 * correction < INVERSE * SCALE * BETA
    # The unique exact correction on these 36 doors is smaller than 2e-7
    # per door, well inside the strict initial 0.04 positivity margin.
    assert 10**7 * min(beta) > 2 * BETA
    return m


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    size = certify()
    print("All 72 terminal totals and 17 central unit gains admit an exact positive half.")
    print(size, "selected collecting-door corrections are bounded by 2e-7 each.")
