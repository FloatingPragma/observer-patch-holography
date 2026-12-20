"""Optional search for finite distance controls. Their verification uses integers."""

from fractions import Fraction
import json
from math import lcm

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

from . import bounds


def fit(bins, target, eps):
    index = {pair: i for i, pair in enumerate(bounds.PAIRS)}

    def pair(i, j):
        return index[min(i, j), max(i, j)]

    rhs = []
    entries = []

    def add(terms, z):
        entries.extend((len(rhs), j, w) for j, w in terms.items())
        rhs.append(z)

    for (i, j), k in bins.items():
        add({pair(i, j): 1, 435 + i: 1, 435 + j: 1}, k)
        add({pair(i, j): -1, 435 + i: -1, 435 + j: -1}, 1 - k - eps)
    for i, j in index:
        for k in set(range(30)) - {i, j}:
            add({pair(i, k): -1, pair(k, j): -1, pair(i, j): 1}, 0)
    add({pair(i, j): 1 for i, j in zip(bounds.ROUTE, bounds.ROUTE[1:])}, 1 - eps / 2)
    row, col, val = zip(*entries)
    mat = coo_matrix((val, (row, col)), shape=(len(rhs), 465))
    limits = [(eps, None)] * 435 + [(0, 4)] * 30
    limits[pair(12, 24)] = (target, target)
    trial = linprog(np.ones(465), A_ub=mat, b_ub=rhs, bounds=limits)
    if not trial.success:
        raise ValueError(trial.message)
    approx = [Fraction(v).limit_denominator(10000) for v in trial.x]
    den = lcm(*(v.denominator for v in approx))
    nums = [int(v * den) for v in approx]
    candidate = dict(denominator=den, distances=nums[:435], delays=nums[435:])
    bounds.verify(bins, candidate, bool(eps))
    return candidate


if __name__ == "__main__":
    _, bins = bounds.panel()
    print(
        json.dumps(
            dict(
                lower=fit(bins, 0.5, 0),
                upper=fit(bins, 1, 0),
                interior=fit(bins, 0.7, 0.1),
            ),
            indent=1,
        )
    )
