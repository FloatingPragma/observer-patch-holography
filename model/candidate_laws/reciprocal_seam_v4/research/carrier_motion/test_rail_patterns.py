"""Second-prime computation with the minors taken directly by FLINT."""

from itertools import combinations

import sympy as sy
from flint import nmod_mat

from . import rail_patterns as pat


def test_profile():
    r = pat.make()
    assert pat.read("rail_patterns") == r
    assert r["lower_bounds"]["4"] == {
        "visits": 5,
        "minors": 630,
        "homogeneous_dimension": 495,
        "rank": 495,
    }
    idx = list(pat.ACTIVE)
    a, b = (pat.decode(m)[idx, idx] for m in pat.read("rail_caps")["responses"][1:3])
    assert a.is_positive_definite and b == b.T


def test_four_by_four_minors_again():
    prime = 1013
    idx = list(pat.ACTIVE)
    K = [pat.decode(m)[idx, idx] for m in pat.read("rail_caps")["responses"][1:6]]
    samples = sy.Matrix(pat.grid(4))
    v = [pat.modular(samples * k.T, prime) for k in K]
    cols = list(combinations(range(9), 4))
    dates = list(combinations(range(5), 4))

    def determinants(t):
        return [
            int(nmod_mat([[v[j][t][i] for i in c] for j in z], prime).det())
            for c in cols
            for z in dates
        ]

    assert nmod_mat([determinants(t) for t in range(495)], prime).rank() == 495
