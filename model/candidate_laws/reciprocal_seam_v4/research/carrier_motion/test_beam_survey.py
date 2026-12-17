"""Exact integer contacts, a spectral certificate and independent held checks."""

import json
from fractions import Fraction as F
from math import comb

import numpy as np
import sympy as sp

from . import beam_survey as b

I = np.eye(27, dtype=np.int64)
X, Y = [I.reshape(3, 3, 3, 27).swapaxes(0, k).reshape(27, 27) for k in (1, 2)]
# Real and imaginary parts in two blocks. U/2 is the cycle GI then GH.
U = np.block([[X + Y, I - X @ Y], [X @ Y - I, X + Y]])
E = np.eye(54, dtype=np.int64)
P = np.array(
    [
        np.diag(np.tile((a == 2).flatten(), 2)).astype(np.int64)
        for a in np.indices((3, 3, 3))
    ]
)
Q = E - 2 * P
J = np.block([[0 * I, -I], [I, 0 * I]])
TRIAL = json.loads(b.RATES.read_bytes())["trials"]


def test_exact_response():
    # A common rotation puts the booked rank-one ray on coordinate 2.
    # The signed traces are integers with a common denominator.
    per = -4 * I + 6 * (X + Y + X @ Y @ X) - 9 * (X @ Y + Y @ X)
    for arm, numer in (("remaining", -2), ("blank", 0), ("selected", 1)):
        a = 40 * I + numer * per
        K = np.kron(np.eye(2, dtype=int), a)
        record = TRIAL[arm]
        assert np.trace(a) == 1080
        gates = [E - P - J @ P, E - P + J @ P, Q]
        A = P.copy()
        for t in range(10):
            factor = 2160 * 4**t
            for G, rate in zip(gates, record["pulse"], strict=True):
                forward = np.einsum("iab,jba->ij", A, G @ K @ G.transpose(0, 2, 1))
                assert np.max(abs(forward / factor - rate[t])) < 2e-13
                y = int(forward[0, 0])
                if t == 1:
                    v = F(1, 3) - F(numer, 60) * (1 if G is Q else F(1, 2))
                    assert F(y, factor) == v
            h = np.einsum("iab,jba->ij", 4**t * E - 2 * A, Q @ K + K @ Q)
            assert np.max(abs((1 + h / (2 * factor)) / 2 - record["match"][t])) < 2e-13
            if t == 1:
                assert (9 * F(int(h[0, 0]), 2 * factor) - 1) / 8 == F(1, 4) + F(
                    numer, 32
                )
            A = U.T @ A @ U


def test_frequency_support():
    assert np.array_equal(U.T @ U, 4 * E)

    # Eight times the cosine of conjugation. Also covers the reverse word.
    def C(y):
        return U.T @ y @ U + U @ y @ U.T

    y = C(Q) - 8 * Q
    y = C(y) - y
    assert not np.any(C(C(y)) - 28 * y)
    # Independent estimate of the filter tolerances from exact powers.
    x = sp.Symbol("x")
    q = ((x - F(1, 8)) * (x * x - F(7, 16)) * F(128, 63)) ** 2
    for p, norm in ((q, F(81, 49)), ((1 - x) * q, F(162, 49))):
        c = [0] * 8
        for (k,), v in sp.Poly(p, x).terms():
            for j in range(k + 1):
                c[abs(k - 2 * j)] += v * comb(k, j) / 2**k
        assert sum(map(abs, c)) == norm
        assert (
            sp.expand(sum(ck * sp.chebyshevt(k, x) for k, ck in enumerate(c)) - p) == 0
        )


def test_ranks_by_input():
    z = sp.Symbol("z")
    r = sp.sqrt(7)
    h, a = 1 - 9 * z / 8, 1 + 9 * z / 4
    q = sp.Matrix([[1, 2, 0], [1, -1, 1], [1, -1, -1]])
    weights = sp.Matrix(
        [
            [1, 4 * a / 21, 0],
            [0, h * (1 - 2 / r) / 3, h * (1 + 2 / r) / 3],
            [0, a / 7, a / 3],
            [0, h * (1 + 2 / r) / 3, h * (1 - 2 / r) / 3],
        ]
    )
    cos = (1, r / 4, F(1, 8), -r / 4)
    # The first four moments plus the polynomial identity determine
    # every symmetrized lag. Check the moments as affine identities.
    per = -4 * I + 6 * (X + Y + X @ Y @ X) - 9 * (X @ Y + Y @ X)
    A = Q.copy()
    for n in range(4):
        W = weights.T * sp.Matrix([sp.chebyshevt(n, x) for x in cos])
        model = q * sp.diag(*W) * q.inv()
        for scale, d in ((0, 40 * I), (1, 18 * per)):
            K = np.kron(np.eye(2, dtype=int), d)
            obs = np.einsum("iab,jba->ij", A, Q @ K + K @ Q)
            m = 9 * sp.Matrix(obs + obs.T) / (8 * 4 * 2160 * 4**n)
            if scale == 0:
                m -= sp.ones(3) / 8
            assert all(sp.simplify(v) == 0 for v in model.diff(z, scale).subs(z, 0) - m)
        A = U.T @ A @ U


def test_stored_and_held():
    d = b.make()
    assert json.loads((b.HERE / "beam_survey.json").read_bytes()) == d
    assert all(v["ranks"] == [2, 2, 2, 2] for v in d["arms"].values())
    assert d["arms"]["blank"]["cosine_defect_trace"] == 0.625
    assert (
        d["filtered_difference"]["raw_three"]["Dirichlet_estimate_difference"] < -0.93
    )
    assert d["held"]["BFA_only"]["measured_G_pi_difference"] == 0
    assert d["held"]["GHI_only"]["measured_G_pi_difference"] < -0.00038
