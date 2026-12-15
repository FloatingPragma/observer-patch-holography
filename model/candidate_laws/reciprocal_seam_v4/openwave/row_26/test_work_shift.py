"""Exact periodic marker checks for work_shift.md. No ring is enrolled."""

from math import isqrt

import sympy as sp


def operators(n):
    """A acts to the right on even sites. S reads the next site."""
    eye = sp.eye(n)
    shift = eye.extract([(i + 1) % n for i in range(n)], range(n))

    def layer(first):
        perm = [(i + 1 if i % 2 == first else i - 1) % n for i in range(n)]
        return eye.extract(perm, range(n))

    def turn(x):
        return (1 - sp.I) * (eye + sp.I * x) / 2

    a = layer(0)
    f = (turn(layer(1)) * turn(a)).expand()
    q, m = sp.zeros(n), sp.zeros(n)

    def odd(i, j):
        v = eye[:, i] - eye[:, j % n]
        return v * v.T / 2

    for i in range(n):
        direction = (-1) ** i
        active = odd(i, i + direction)
        idle = odd(i, i - direction)
        u = eye - (1 + sp.I) * active
        site = (active + 2 * u.H * idle * u).expand()
        q += site
        m -= direction * site

    d = (shift - shift.T) / 2 - (shift**2 - shift.T**2) / 4
    assert q == (2 * eye - (1 - sp.I) * f - (1 + sp.I) * f.H).expand()
    assert m == (d * a - a * d - 2 * sp.I * d).expand()
    return shift, f, q, m


def test_bulk_and_fixed_origin():
    for n in (4, 6, 8, 10, 12):
        shift, f, q, m = operators(n)
        for x, y in ((q, m), (m, f), (q, f), (shift**2, f)):
            assert (x * y - y * x).expand() == sp.zeros(n)
        assert (shift * f - f * shift).expand().is_zero_matrix == (n == 4)
        assert q * sp.ones(n, 1) == m * sp.ones(n, 1) == sp.zeros(n, 1)
        # At k=0 the other branch fixes the scale for the Q-only control.
        alt = sp.Matrix([(-1) ** j for j in range(n)])
        assert q * alt == 4 * alt and m * alt == sp.zeros(n, 1)


def test_only_possible_rational_cosine_squares():
    # 4 cos² k − 2 an integer, with |cos k| strictly between 0 and 1.
    for j in (1, 2, 3):
        squared = sp.Rational(j, 8 - j)
        assert isqrt(squared.p) ** 2 != squared.p or isqrt(squared.q) ** 2 != squared.q


def test_exceptional_four():
    shift, _, _, m = operators(4)
    p = m / (2 * sp.sqrt(2))
    assert p.is_hermitian
    assert (p**3 - p).expand() == sp.zeros(4)
    # exp(iπp) = I−2p² on the exact eigenvalue set {−1,0,1}.
    assert (sp.eye(4) - 2 * p**2).expand() == shift**2 != sp.eye(4)
