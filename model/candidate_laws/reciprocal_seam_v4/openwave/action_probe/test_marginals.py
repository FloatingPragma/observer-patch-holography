"""Separate local data can agree at the wrong price off the matched launch family."""

import numpy as np

from . import difference as v


def test_two_blind_arms_and_shared_lottery():
    n = 44
    # A mark at the appointed stop. Equal blank and occupied weights.
    e, d, o = seeds = np.zeros((3, n))
    seeds[:, 20:24] = [[1, 1, 0, 0], [1, 1, -1, -1], [1, -1, 0, 0]]
    seeds /= np.linalg.norm(seeds, axis=1)[:, None]
    _, F, _, _ = v.d.forms(n)
    R, S = v.d.hermitian(F), v.d.hermitian(-1j * F)
    products = [np.outer(a, b) for a in (e, o) for b in (d, o)]
    p = 1 / 2

    def local_mean(matrix, rho):
        return sum(np.vdot(part, rho).real for part in v.m.split(matrix)) / p

    left = np.stack([p * x @ x.T for x in products])
    right = np.stack([p * x.T @ x for x in products])
    np.testing.assert_allclose(right[0], right[2], atol=1e-14, rtol=0)
    np.testing.assert_allclose(left[0], left[1], atol=1e-14, rtol=0)
    # Joint price divided by N. Reconstruct from same-run sign products.
    joint = []
    for x in products:
        price = 0.0
        for a, b in [(R, S), (S, R)]:
            for i in v.d.parts(a):
                for j in v.d.parts(b):
                    price -= np.vdot(x, i @ x @ j.T).real
        joint.append(price)
        np.testing.assert_allclose(price, -np.vdot(x, F @ x @ F.T).imag, atol=1e-14)
    np.testing.assert_allclose(joint, [1 / 2, 0, -1 / 4, -1 / 2], atol=1e-14)

    one = 4 * S @ R
    two = v.forms(n)[0]
    mixes = np.array([[1, 2, 1, 0], [2, 1, 0, 1]]) / 4
    for data, score in [(left, one), (right, two)]:
        low, high = np.einsum("ab,bij->aij", mixes, data)
        np.testing.assert_allclose(low, high, atol=1e-14)
        for rho in (low, high):
            np.testing.assert_allclose(-local_mean(score, rho), 1 / 4, atol=1e-14)
    np.testing.assert_allclose(mixes @ joint, [1 / 16, 1 / 8], atol=1e-14)
