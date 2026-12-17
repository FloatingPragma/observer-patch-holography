"""Exact local test of the CD angular lengths against a spacelike de Sitter slice."""

import json
from functools import cache

import numpy as np
import sympy as s

from ...openwave.row_26 import angular_form as a
from .registration import digest
from .slice import MANIFEST, RELEASE, RUN

PILOT = a.m.OUT
CONTRASTS = a.e.OUT
WINDOWS = (("0.00086", "0.00087"), ("0.085", "0.086"), ("0.399", "0.400"))


@cache
def comparisons():
    """Fifteen real profile comparisons from the deposited Hermitian forms."""
    source = json.loads(CONTRASTS.read_bytes())
    pilot = json.loads(PILOT.read_bytes())
    assert source["manifest_sha256"] == pilot["manifest_sha256"] == MANIFEST
    assert source["sites"] == "ABCDF" and source["receiver"] == "CD"
    assert source["complement"] == "ABEFGHI"
    assert np.array_equal(pilot["pilot_times_64"], 64 * a.m.pilot())
    assert np.allclose(pilot["centre"], a.m.CENTRE, atol=1e-14, rtol=0)

    def form(key):
        data = source[key]
        mat = (s.Matrix(data["real"]) + s.I * s.Matrix(data["imag"])) / source[
            "denominator"
        ]
        assert mat.H == mat
        return mat

    H = form("derivative")
    K = form("initial") + a.REF * H
    L = a.launch()
    B = s.re((L.conjugate() @ K @ L.T).expand())
    assert B == B.T and all(a.sign(a.det(B[:j, :j])) > 0 for j in range(1, 6))
    return B, s.re((L.conjugate() @ H @ L.T).expand())


def gradient(q, d):
    """Twice d*m times the covector d log |QY|. Only the first four jets enter."""
    # Derivatives of v duplicate existing rows in the four-row determinant.
    # Derivatives of the other three rows contribute 2 M_ij times the last.
    cof = []
    for i in range(1, 4):
        part = s.Matrix(q[:4, :4])
        part[i, :] = q[4, :4]
        cof.append(a.det(part))
    dd = (4 * a.M @ s.Matrix(cof)).expand()
    return (q[0, 0] * dd - 2 * d * q[1:4, 0]).expand()


def roots(Z, mass, top, d):
    """Bracket the three positive principal curvatures in Q(√5) without eigensolvers."""
    # g = Z / mass² and h = 2 sqrt(top / (mass*d)) M.
    # Square the pencil before taking its determinant. M is positive definite.
    form = (Z @ a.simplified(a.M.inv()) @ Z).expand()
    scale = (4 * mass**3 * top).expand()

    def test(t):
        op = (scale * a.M - s.Rational(t) ** 2 * d * form).expand()
        return a.sign(a.det(op))

    signs = [[test(t) for t in pair] for pair in WINDOWS]
    assert signs == [[1, -1], [-1, 1], [1, -1]]
    return signs


def gain_response():
    """Different ruler. Fix the zero-source length by the reference profile."""
    B, H = comparisons()
    j = a.jets()
    inverse = a.simplified(a.M.inv())

    def data(form):
        q = (j @ form @ j.T).expand()
        hessian = 2 * q[1:4, 1:4] + 4 * a.M * q[0, 4]
        return q[0, 0], 2 * q[1:4, 0], (inverse @ hessian).trace().expand()

    m, u, t = data(B)
    h, w, r = data(H)
    # Scalar variation for g_p=(m_ref/m_p)M at the flat reference.
    num = (
        2
        * (
            r * m**2
            - h * t * m
            - 2 * m * (u.T @ inverse @ w)[0]
            + 2 * h * (u.T @ inverse @ u)[0]
        ).expand()
    )

    def bound(x, y, lo, hi):
        assert a.sign(y) == 1
        assert a.sign(x - s.Rational(lo) * y) > 0
        assert a.sign(x - s.Rational(hi) * y) < 0
        return [lo, hi]

    return {
        "log_length_slope": bound(-h, 2 * m, "0.07825", "0.07826"),
        "scalar_slope": bound(num, m**3, "18.1615", "18.1616"),
    }


def report():
    j = a.jets()
    q = (j @ comparisons()[0] @ j.T).expand()
    m = q[0, 0]
    Z = (m * q[1:4, 1:4] - q[1:4, 0] @ q[0, 1:4]).expand()
    d = a.det(q[:4, :4])
    top = a.det(q)
    assert a.sign(d) == a.sign(top) == a.sign(m) == 1
    w = gradient(q, d)
    lower, upper = "0.5956", "0.5958"
    assert a.sign(w[0] - s.Rational(lower) * 2 * m * d) > 0
    assert a.sign(w[0] - s.Rational(upper) * 2 * m * d) < 0
    return {
        "release": RELEASE,
        "run": RUN,
        "manifest_sha256": MANIFEST,
        "pilot_sha256": digest(PILOT),
        "contrasts_sha256": digest(CONTRASTS),
        "receiver": "CD",
        "other_group": "ABEFGHI",
        "GH_odd": str(a.REF),
        "cut": 12,
        "principal_intervals": [list(p) for p in WINDOWS],
        "determinant_signs": roots(Z, m, top, d),
        "first_d_log_N_interval": [lower, upper],
        "scope": "Slice obstruction for exact intrinsic angular lengths with one constant length factor.",
        "alternative_with_flat_calibration": gain_response(),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
