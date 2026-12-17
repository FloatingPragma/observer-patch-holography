"""Can a fixed reciprocal aperture supply the angular multiplicities of a spherical scalar?"""

import json
import math
from fractions import Fraction as F
from itertools import combinations_with_replacement, pairwise

import numpy as np
import scipy.linalg as sl
import sympy as sy
from flint import nmod_mat

from .rail_layers import ACTIVE, positive
from .rail_live import HERE, digest, inputs, read
from .rail_trains import modular


def returns():
    _, _, edges, K, *_ = inputs()
    idx = list(ACTIVE)
    H = [a[idx, idx] for a in K[1:14]]
    positive(H[0])
    return [edges[i] for i in idx], H


def powers(d):
    return list(combinations_with_replacement(range(9), d))


def coefficients(H):
    return [[(1 + (i != j)) * a[i, j] for i, j in powers(2)] for a in H]


def slots(d):
    cols = {p: i for i, p in enumerate(powers(d))}
    rows = [[cols[tuple(sorted(a + b))] for b in powers(2)] for a in powers(d - 2)]
    return np.array(rows), len(cols)


def products(h, d):
    I, width = slots(d)
    M = np.zeros((len(h), len(I), width), dtype=h.dtype)
    M[:, np.arange(len(I))[:, None], I] = h[:, None, :]
    return M.reshape(-1, width)


def rank(q, d, p):
    M = products(np.array(modular(sy.Matrix(q), p)), d)
    return nmod_mat(M.tolist(), p).rank()


def quantitative(q):
    """Float linear algebra proposes coefficients. Integer arithmetic certifies the inequalities."""
    # Seek z_i^5 from cubic multiples of all forms. No solution values are used
    # without checking all coefficient errors, including zeros.
    M = products(np.array(q, dtype=float), 5)
    I, width = slots(5)
    terms = powers(5)
    targets = [terms.index((i,) * 5) for i in range(9)]
    Y = np.eye(width)[targets, :]
    candidate = sl.lstsq(M.T, Y.T, lapack_driver="gelsy")[0].T
    scale = 10**9
    den = math.lcm(*(int(a.q) for row in q for a in row))
    T = np.array([[int(v * den) for v in row] for row in q], dtype=object)
    costs = []
    for target, v in zip(targets, candidate, strict=True):
        rounded = [round(float(x) * scale) for x in v]
        c = np.array(rounded, dtype=object).reshape(len(q), len(I))
        # Check the expansion with no floating products.
        out = [0] * width
        for row, addresses in zip((c.T @ T).tolist(), I.tolist(), strict=True):
            for w, j in zip(row, addresses, strict=True):
                out[j] += w
        out[target] -= scale * den
        err = F(sum(map(abs, out)), scale * den)
        norm = F(sum(map(abs, rounded)), scale)
        assert err < F(1, 50) and norm < 22 * 10**9
        costs.append((err, norm))
    return costs


def inertia(K, value):
    A = K[0]
    B = 2 * A - K[1]
    H = B - sy.Rational(value) * A
    signs = [int(sy.sign(H[:j, :j].det())) for j in range(10)]
    assert 0 not in signs
    return {
        "point": str(value),
        "signs": signs,
        "below": sum(a != b for a, b in pairwise(signs)),
    }


def make():
    keys, H = returns()
    q = coefficients(H)
    certificates = {str(p): rank(q, 4, p) for p in (1009, 1013)}
    assert set(certificates.values()) == {495}
    quantitative(q)
    cut = [inertia(H, F(667, 1000)), inertia(H, F(9, 10))]
    assert [r["below"] for r in cut] == [5, 8]
    return {
        "scope": "2a. Fixed real instantaneous reciprocal preparations on the nine active directions, calibrated pilot differences on held copies. No exclusion of temporally extended probes or an effective limit.",
        "source": read("rail_caps")["source"],
        "inputs": {
            name: digest(HERE / name)
            for name in (
                "rail_caps.json",
                "rail_layers.json",
                "rail_ninth.json",
                "rail_extension.json",
                "rail_trains.json",
            )
        },
        "ordered_links": keys,
        "visits": 13,
        "monomial_rows": 585,
        "columns": 495,
        "ranks": certificates,
        "quintic_witness": {
            "coefficient_error_below": "1/50",
            "gain_below": 22 * 10**9,
            "pair_defect_above": "1/25000000000",
            "normalization": "max |p_i+i q_i| = 1",
        },
        "angular_nine": {
            "inertia": cut,
            "operator_error_above": "233/2000",
            "norm": "second response whitened by first response",
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
