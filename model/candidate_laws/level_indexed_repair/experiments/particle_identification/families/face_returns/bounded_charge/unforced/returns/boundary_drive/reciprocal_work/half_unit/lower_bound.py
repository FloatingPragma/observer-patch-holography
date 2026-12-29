"""Prove a lower price on a held deposit from named calibration hypotheses.

SciPy proposes a test vector. The conclusion follows only from the two checked
integer inequalities, independently of convergence or LP optimality.
"""

from fractions import Fraction
import gzip
import json
from math import lcm
from pathlib import Path
from runpy import run_path
import struct

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
TARGET = 6259
CALIBRATION = (3225, 3048, 3046, 2875, 2388, 3227, 2877, 1582, 3432)


def certify():
    sites, rows, exits = run_path(str(HERE.parents[4] / "outlet_fraction/read.py"))["graph"]()
    weights = json.loads((HERE / "bound_weights.json").read_text())
    denominator = weights["denominator"]
    pins = {int(u): v for u, v in weights["pins"].items()}
    assert set(pins) == set(CALIBRATION) | {v for u in CALIBRATION for v in rows[u]}
    assert len(pins) == 25
    index = {u: i for i, u in enumerate(sites)}
    n = len(sites)
    archive = {}
    coefficients = {}
    for name, weight in weights["programs"].items():
        file, cmd = name.split(";")
        if file not in archive:
            archive[file] = json.loads(gzip.decompress((HERE.parent / (file + ".json.gz")).read_bytes()))
        data = archive[file]
        gate, arm = cmd.split(":")
        if "gates" in data:
            assert data["sites"] == sites
            record = data["gates"][gate]["panel"][arm]
        else:
            record = data[gate][int(arm)]
        paid = bytes.fromhex(record["paid"])
        assert len(paid) == 12 * n
        counts = tuple(struct.unpack_from("<I", paid, 12 * index[u] + 4 * k)[0] for u, k in exits)
        assert counts not in coefficients and sum(counts) > 0
        coefficients[counts] = Fraction(weight, denominator * sum(counts))
    assert len(coefficients) == 34

    scale = 10**10 * lcm(denominator, *(v.denominator for v in coefficients.values()))
    near = [[index.get(v, n) for v in rows[u]] for u in sites]
    entries = [(i, i, 3) for i in range(n)]
    entries += [(i, j, -1) for i, neighbours in enumerate(near) for j in neighbours if j < n]
    row, col, values = zip(*entries)
    factor = splu(csc_matrix((values, (row, col)), shape=(n, n), dtype=float))

    def laplace(vec):
        p = [*vec, 0]
        return [3 * p[i] - sum(p[j] for j in neighbours) for i, neighbours in enumerate(near)]

    rhs = [0] * n
    rhs[index[TARGET]] = scale
    for u, v in pins.items():
        rhs[index[u]] -= v * (scale // denominator)
    # Integer iterative refinement only constructs the proposed dual vector.
    trial = [0] * n
    for _ in range(3):
        residual = [v - a for v, a in zip(rhs, laplace(trial), strict=True)]
        step = factor.solve(np.array(residual, dtype=float))
        trial = [v + round(delta) for v, delta in zip(trial, step, strict=True)]
    error = max(abs(v - a) for v, a in zip(rhs, laplace(trial), strict=True))
    barrier = [round(8 * v) for v in factor.solve(np.ones(n))]
    assert min(laplace(barrier)) >= 1 and min(barrier) > 0
    lower = [v - error * b for v, b in zip(trial, barrier, strict=True)]

    assert all(v <= b for v, b in zip(laplace(lower), rhs, strict=True))
    demand = [0] * len(exits)
    for counts, coefficient in coefficients.items():
        scaled = coefficient.numerator * (scale // coefficient.denominator)
        for j, count in enumerate(counts):
            demand[j] += count * scaled
    assert all(lower[index[u]] >= cost for (u, _), cost in zip(exits, demand, strict=True))
    bound = Fraction(sum(pins.values()), denominator)
    bound += sum(weight * sum(counts) for counts, weight in coefficients.items())
    assert bound == Fraction(52683, 100000) > Fraction(1, 2)
    return bound


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("25 unit calibrations and 34 outlet histograms certify held coefficient >=", certify())
