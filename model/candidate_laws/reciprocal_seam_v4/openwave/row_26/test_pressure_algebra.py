"""Exact score corners, indistinguishable launches and a joint terminal meter."""

from itertools import product
import numpy as np
import sympy as s

from . import one_visit

ID = s.eye(27)


def swap(i, j):
    order = np.arange(27).reshape((3,) * 3).swapaxes(i, j).ravel()
    return ID[:, order.tolist()]


X = swap(0, 2)
A = swap(0, 1)
B = swap(1, 2)
R = B * A
D = s.I * (R - R.T) / 2
C = (3 * ID - A - B - X) / 2
M = (2 * ID - R - R.T) / 3
Z = -2 * D / s.sqrt(3)
L = (M + Z) / 2
H = (M - Z) / 2
W = (A + B + X) / 3
F = (ID + W + Z) / 2
P = (ID - X) / 2
CLICK = (ID + X) / 4


def equal(a, b):
    x = s.expand(a - b)
    if isinstance(x, s.MatrixBase):
        assert x == s.zeros(*x.shape)
    else:
        assert x == 0


def test_full_corner_and_blind_launches():
    turn = (ID + s.I * B) / (1 + s.I)
    equal((ID - B) / 2 + turn.H * (ID - A) * turn, C + D)
    equal((C + D) * L, (3 - s.sqrt(3)) / 2 * L)
    equal((C + D) * H, (3 + s.sqrt(3)) / 2 * H)
    equal(F * F, F)
    equal(F, F.H)
    equal(F.trace(), 18)
    equal(W * W, ID - M)
    equal(W * Z, s.zeros(27))
    equal(X * L * X, H)
    equal(X * Z * X, -Z)
    equal(F * P * F + (ID - F) * P * (ID - F), C / 3)
    corner = s.expand(F * P * (ID - F))
    equal(corner * corner.H, L / 4)
    equal(corner.H * corner, H / 4)
    equal(L.trace(), 8)
    equal(H.trace(), 8)
    equal(18**2 + 9**2 + 2 * 18 * 9, 27**2)
    # The two real-space launches use only the three placements of colour 1.
    v = 3 * L[:, 9]
    equal((v.H * v)[0], 3)
    reduced = s.expand((v * v.H + X * v * v.H * X) / 6)
    for sign in (-1, 1):
        x = v + sign * X * v
        rho = s.expand(x * x.H / 6)
        equal(rho.trace(), 1)
        equal(X * x, sign * x)
        equal(F * rho * F + (ID - F) * rho * (ID - F), reduced)
        equal((P * rho).trace(), s.Rational(1 - sign, 2))
        equal((CLICK * rho).trace(), s.Rational(1 + sign, 4))


def test_match_and_joint_meter():
    measured = np.zeros((27, 27), complex)
    for basis in one_visit.bases():
        for ket in basis.T:
            ray = np.outer(ket, ket.conj())
            measured += np.kron(ray, np.kron(np.eye(3), ray)) / 4
    np.testing.assert_allclose(
        measured, np.array(CLICK, dtype=complex), atol=1e-14, rtol=0
    )
    # Supply the square-root match meter, then read the score band.
    even = ID - P
    hit = even / s.sqrt(2)
    miss = P + hit
    equal(hit.H * hit, CLICK)
    equal(miss.H * miss, ID - CLICK)
    effects = {
        (i, j): k.H * f * k
        for (i, k), (j, f) in product(enumerate([hit, miss]), enumerate([F, ID - F]))
    }
    equal(effects[0, 0] + effects[0, 1], CLICK)
    flag = effects[0, 0] + effects[1, 0]
    equal(2 * flag - ID, W + Z / s.sqrt(2))

    # After the same match meter read all four score frequencies.
    def after(op):
        return hit * op * hit + miss * op * miss

    equal(after(M), M)
    equal(after(C), C)
    equal(after(D), D / s.sqrt(2))
    equal(ID - 2 * CLICK + s.sqrt(2) * after(D), P + D)
    # A sharp sign first erases the mixed score contrast completely.
    equal(2 * (even * F * even + P * F * P) - ID, W)
    equal(F * CLICK * F + (ID - F) * CLICK * (ID - F), (ID - C / 3) / 2)
    for order in (1, -1):
        v = 3 * (L if order == 1 else H)[:, 9]
        equal(s.simplify((v.H * flag * v)[0] / 3 - (1 + order / s.sqrt(2)) / 2), 0)
