"""Replay asynchronous projective terminal readings and verify the source planes."""

from itertools import product
import json
import numpy as np
import sympy as sp
from . import rim_clock as h


def sequential(stops):
    # Evolve every word even after the first terminal measurement. Projective
    # readings include the back action and use no reordering of native visits.
    words = np.arange(128).reshape((2,) * 7)
    indices = np.arange(128)
    axes = np.array(list(product([-1, 1], repeat=3)))
    u = np.zeros((8, 128, 7), complex)
    for j in range(7):
        u[:, 1 << (6 - j), j] = 1
    for n in range(6, max(stops) + 1):
        for edge in ("CD BF", "DE AB", "DG", "BC")[(n - 6) % 4].split():
            i, j = map("ABCDEFG".index, edge)
            u = (u + 1j * u[:, words.swapaxes(i, j).ravel()]) / (1 + 1j)
        for pos, time in enumerate(stops):
            if n == time:
                refl = indices ^ (1 << (5 - pos))
                u = (u + axes[:, pos, None, None] * u[:, refl]) / 2
    ops = u.conj().transpose(0, 2, 1) @ u
    np.testing.assert_array_equal(ops.sum(axis=0), np.eye(7))
    return 8 * np.einsum("kij,xji->kx", h.PREPARATIONS, ops).real


def test_replay_and_entropy():
    receipt = h.receipt()
    assert receipt == json.loads(h.OUT.read_text())
    grid = [
        [(4, 0), (4, 4), (4, 0)],
        [(3, 3), (2, 4), (4, 4)],
        [(4, 0), (3, 3), (4, 0)],
    ]
    for t, i, j in product([9, 10], range(3), range(3)):
        entry = receipt["entries"][f"{t}-{i}{j}"]
        num = sequential(entry["BCD"])
        np.testing.assert_array_equal(num, entry["numerators"])
        np.testing.assert_array_equal(num[0], [10, 6, 6, 6, 6, 6, 6, 10])
        np.testing.assert_array_equal(num.sum(axis=1), [56, 0, 0])
        ds = -num[1:] @ np.log(num[0] / 56) / 2 / np.log(5 / 3)
        np.testing.assert_allclose(ds, entry["entropy_quarters"], atol=1e-14)
        assert tuple(entry["entropy_quarters"]) == (
            grid[i][j] if t == 9 else grid[j][i]
        )
        for v in num[1:]:
            assert np.all(num[0] > abs(v) / 32)


def test_mirror_for_entire_stationary_space():
    w = h.apply(h.FORWARD)
    f = h.g.a.F
    np.testing.assert_array_equal(h.P @ w @ h.P @ w, f)
    # C cyclic proves simple spectrum. Powers of F span its commutant.
    basis = np.stack([np.linalg.matrix_power(f, j) for j in range(7)])

    def exact(z):
        return sp.Rational(float(z.real)) + sp.I * sp.Rational(float(z.imag))

    assert sp.Matrix(
        [[exact(z) for z in row] for row in basis[:, :, 2]]
    ).det() == sp.Rational(1, 16384)
    for i, j in product(range(3), repeat=2):
        u = h.cut(9, i, j)
        v = h.P @ h.cut(10, j, i)
        np.testing.assert_array_equal(u @ basis @ u.conj().T, v @ basis @ v.conj().T)
    # The condition is discriminating. A local launch is nonstationary.
    trial = np.diag([0, 0, 1, 0, 0, 0, 0])
    assert np.max(abs(h.P @ w @ trial @ w.conj().T @ h.P - trial)) >= 0.5
