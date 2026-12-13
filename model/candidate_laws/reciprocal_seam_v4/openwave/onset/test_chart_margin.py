"""Direct two-chart launches, a tight leakage example and an accumulating error."""

import numpy as np
from scipy.linalg import expm

from . import chart_margin as m
from . import two_charts as t


F = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
PAIR = np.kron(F, F)
ID = np.eye(9)
SWAP = ID.reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
EVEN, ODD = (ID + SWAP) / 2, (ID - SWAP) / 2


def error(kraus):
    # Nine launches in each chart. Count every output beyond the nine as failure.
    total = 0.0
    for basis in (ID, PAIR):
        for j in range(9):
            allowed = np.unique([j, 3 * (j % 3) + j // 3])
            for k in kraus:
                out = k @ basis[:, j]
                amp = basis[:, allowed].conj().T @ out[:9]
                total += (
                    np.linalg.norm(out[:9] - basis[:, allowed] @ amp) ** 2
                    + np.linalg.norm(out[9:]) ** 2
                )
    return total / 18


def test_exact_and_controls():
    edges = tuple(tuple(x["edge"]) for x in t.check_chart(False)["contacts"])
    for index in (0, 1):
        assert error([t.native(edges, index)]) < 1.0e-27
    assert m.spectrum() == {0: 10, 9: 1, 27: 2, 81: 2}
    for ks in ([ID], [SWAP], [EVEN - 1j * ODD], [EVEN, ODD]):
        assert error(ks) < 1.0e-28
    assert error([ID[:, [j]] @ ID[[j], :] for j in range(9)]) > 0.4
    assert m.bounds(1e-6, 15)[0] < 0.0096
    assert m.bounds(1e-8, 150)[1] < 0.098


def test_tight_leakage_and_normalization():
    x = np.diag([(0, 1, -1)[(j - i) % 3] for i, j in np.ndindex(3, 3)])
    y = PAIR.conj().T @ x @ PAIR
    keep = np.logical_or(ID, SWAP)
    h = x + np.sqrt(3) * PAIR @ (keep * y) @ PAIR.conj().T
    u = expm(1j * 1.0e-4 * h)
    # Add small out-of-sector and monitoring branches on a second run.
    loss = np.zeros((10, 9))
    loss[-1, 0] = 0.01
    d = ID.copy()
    d[0, 0] = np.sqrt(0.9999)
    for ks in (
        [u],
        [np.pad(k @ u @ d, ((0, 1), (0, 0))) for k in (EVEN, ODD)] + [loss],
    ):
        v = np.vstack(ks)
        np.testing.assert_allclose(v.conj().T @ v, ID, atol=1e-13)
        w = np.zeros_like(v)
        fixed = np.zeros_like(v)
        for proj in (EVEN, ODD):
            e = np.array([np.vdot(proj, k[:9]) for k in ks]) / proj.trace()
            block = np.pad(proj, ((0, ks[0].shape[0] - 9), (0, 0)))
            w += np.kron(e[:, None], block)
            fixed += np.kron((e / np.linalg.norm(e))[:, None], block)
        np.testing.assert_allclose(fixed.conj().T @ fixed, ID, atol=1e-13)
        eps = error(ks)
        leak, dist = m.bounds(eps, 1)
        assert np.linalg.norm(v - w) ** 2 <= leak + 1.0e-15
        assert np.linalg.norm(v - fixed) <= dist + 1.0e-13
        if len(ks) == 1:
            assert np.linalg.norm(v - w) ** 2 > 0.999999 * leak


def test_no_permanent_guarantee():
    t = np.pi / 1500
    d = np.diag([1, 1, np.exp(1j * t)])
    k = np.kron(d, d)
    q = 4 * np.sin(t / 2) ** 2 / 9
    assert abs(error([k]) - (2 * q - 7 * q * q / 3)) < 1.0e-14
    assert error([k]) < 1.0e-6
    # Signal in the middle participates in both visits. Background is unchanged.
    plus = np.array([0.0, 1.0, 1.0]) / np.sqrt(2)
    minus = np.array([0.0, 1.0, -1.0]) / np.sqrt(2)
    start = np.kron(np.kron(ID[0, :3], plus), ID[0, :3])
    wrong = np.kron(np.kron(ID[0, :3], minus), ID[0, :3])
    sweep = np.kron(k, np.eye(3)) @ np.kron(np.eye(3), k)
    assert abs(np.vdot(wrong, np.linalg.matrix_power(sweep, 750) @ start)) > 1 - 1.0e-11
