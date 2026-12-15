"""Monotonicity of two response geometries with identical reference angles."""

from functools import cache
from math import comb
from pathlib import Path
import json

import numpy as np
import sympy as s

from . import exchange_form as e
from . import spot_metric as m

OUT = Path(__file__).with_suffix(".json")
ROOT = s.sqrt(5)
P = s.Symbol("p", real=True)
REF = s.Rational(1, 3)
DIALS = [REF / 2, REF, 3 * REF / 2]
M = (1 + ROOT / 5) * s.eye(3) - ROOT * s.ones(3) / 5


def simplified(a):
    return a.applyfunc(lambda x: s.expand(s.radsimp(x)))


@cache
def launch():
    """Use oblique coordinates to work entirely over Q(√5,i)."""
    positions = s.Matrix([[1, 0, 0], [0, 0, 0], [0, 1, 0], [-1, 1, 0], [0, 0, 1]])
    assert np.allclose(np.array(positions, float) @ m.FRAME, m.stations()[m.INDEX])
    moment = (positions @ M @ positions.T).diagonal().T
    bary = simplified(s.Matrix.hstack(s.ones(5, 1), positions, moment).inv())
    targets = s.Matrix.hstack(bary, bary[:, 1:], s.zeros(5, 1))
    table = 64 * m.pilot()
    assert np.array_equal(table, np.rint(table))
    coeff = 64 * targets @ s.Matrix(table.astype(int)).inv().T
    return (coeff[:, :5] + s.I * coeff[:, 5:]).expand()


def jets():
    y = simplified(5 * s.Matrix([4, 2, -1]) / (21 - 4 * ROOT / 5))
    j = s.eye(5)
    j[0, 1:4] = y.T
    j[0, 4] = (y.T @ M @ y)[0].expand()
    j[1:4, 4] = (2 * M @ y).expand()
    assert j.det() == 1
    return j


@cache
def control():
    k, h = e.group(12, "CD")
    base = k + REF * h
    z = s.Matrix([0, 0, 0, -1, 1])
    gain = (z.H @ base @ z)[0].expand()
    assert gain == s.Rational(37, 384)
    turn = (s.eye(5) - 2 * z @ z.H @ base / gain).expand()
    assert (turn @ turn).expand() == s.eye(5)
    assert (turn.H @ base @ turn).expand() == base
    return turn


def det(q):
    return q.det(method="berkowitz").expand()


def bernstein(expr):
    """Exact sign on [1/6,1/2] from the Bernstein coefficients."""
    t = s.Symbol("t")
    poly = s.Poly(expr.subs(P, (1 + 2 * t) / 6), t)
    n = poly.degree()
    return [
        sum(poly.nth(i) * comb(j, i) / comb(n, i) for i in range(j + 1)).expand()
        for j in range(n + 1)
    ]


def sign(a):
    """Sign of a rational plus a rational multiple of √5 by squaring."""
    v = a.expand()
    u = v.coeff(ROOT)
    r = v - u * ROOT
    assert r.is_Rational and u.is_Rational
    if s.sign(u) == s.sign(r) or r == 0:
        return int(s.sign(u))
    return int(s.sign(r) * s.sign(r * r - 5 * u * u))


@cache
def proof(reflected=False):
    coef = launch()
    if reflected:
        coef = (coef @ control().T).expand()
    k, h = e.group(12, "CD")
    b = s.re((coef.conjugate() @ (k + P * h) @ coef.T).expand())
    # The least positive form is at the greatest dial, by ColourTransfer.lower.
    low = b.subs(P, DIALS[-1]).expand()
    assert all(sign(det(low[:i, :i])) == 1 for i in range(1, 6))
    j = jets()
    q = (j @ b @ j.T).expand()
    mass = q[0, 0]
    sub = (mass * q[1:4, 1:4] - q[1:4, 0] @ q[0, 1:4]).expand()
    trace = (simplified(M.inv()) @ sub).trace().expand()
    d = det(q[:4, :4])
    num = (8 * M.det().expand() * det(b) * mass * trace).expand()
    deriv = (s.diff(num, P) * d - 2 * num * s.diff(d, P)).expand()
    coeffs = bernstein(deriv)
    assert all(sign(t) == (-1 if reflected else 1) for t in coeffs)
    a = (j[0, :] @ coef).expand()
    unit_gain = mass.subs(P, REF) / (a @ a.H)[0].expand()
    return num, d, deriv, coeffs, unit_gain


def summary(reflected):
    n, d, y, c, gain = proof(reflected)
    return dict(
        centre_idle=float(gain.evalf(35)),
        scalar=[float((6 + n.subs(P, p) / d.subs(P, p) ** 2).evalf(35)) for p in DIALS],
        slope=float((y.subs(P, REF) / d.subs(P, REF) ** 3).evalf(35)),
        bernstein_signs=[sign(t) for t in c],
    )


def report():
    return dict(
        manifest_sha256=m.reg.DIGEST,
        scope="Intrinsic angular lengths on two prepared families. No assignment to proper distance.",
        odds=list(map(str, DIALS)),
        pilot=summary(False),
        reflected=summary(True),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
