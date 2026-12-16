"""A three-stop counterexample and a transmitting stationary control."""

import json

import numpy as np
from scipy.linalg import eigh, expm, toeplitz

from . import thermal_transfer as tt


def test_first_obstruction():
    # At two sweeps only the extreme hop from the second site can reach
    # the translated even cell. D uses the signed difference of cells.
    # Compute both directions by exact dyadic sums, before normalization.
    for sender, receiver in [(6, 10), (10, 6)]:
        u = np.zeros((20, 2), complex)
        u[sender : sender + 4] = [[1, 1], [1, 1], [0, -1], [0, -1]]
        probes = u[sender : sender + 4].copy()
        for t in range(3):
            for dest, expected in (
                (sender, [1, -0.25 - 0.5j, -0.125]),
                (receiver, [0, 0, (1 - 2j) / 32]),
            ):
                w = (probes * u[dest : dest + 4]).sum(axis=0)
                assert w[0] * w[1] / 8 == expected[t]
            for shift in (0, 1):
                pairs = u[shift : len(u) - shift].reshape(-1, 2, 2)
                pairs[:] = ((1 - 1j) * pairs + (1 + 1j) * pairs[:, ::-1]) / 2

    a = np.array([1, -0.25 - 0.5j, -0.125])
    h = np.array([0, 0, (1 - 2j) / 32])
    c = toeplitz(a)
    assert np.array_equal(c.real @ np.array([4, 0, -4]), 9 * c.imag[:, 1])
    assert abs(tt.check(a, a, h, h) - (7 - 1j) / 2592) < 1e-14
    assert abs(tt.check(a, a, a / 4, a / 4)) < 1e-14


def test_joint_clock_against_full_spectrum():
    a = np.array([1, -0.25 - 0.5j, -0.125])
    h = np.array([0, 0, (1 - 2j) / 32])
    c, gen = tt.joint(a, h)
    assert np.linalg.eigvalsh(c).min() > 0.20
    w, u = eigh(1j * c.imag, c.real)
    assert np.allclose(w[-2:] ** 2, [404 / 851, 4 / 7], atol=1e-13, rtol=0)
    move = (u * np.exp(-0.25j * np.arctanh(w))) @ u.conj().T @ c.real
    assert np.max(abs(move - expm(gen / 8))) < 1e-13
    assert np.max(abs(move.T @ c @ move - c)) < 1e-13
    best = np.linalg.solve(c.real[:3, :3], c.real[:3] @ gen[:, 1])
    miss = gen[:, 1] - np.r_[best, np.zeros(3)]
    assert 0.09845 < np.sqrt(miss @ c.real @ miss) < 0.09846
    assert np.max(abs(tt.joint(a, a / 4)[1][3:, :3])) < 1e-14


def test_fixed_contrast_excludes_direct_sweep():
    a = np.array([1, -0.25 - 0.5j, -0.125])
    h = np.array([0, 0, (1 - 2j) / 32])
    c, gen = tt.joint(a, h)
    z = np.tile([1, -1 / 8, 1], 2)
    # All entries in these three checks are exact small dyadic rationals.
    assert not np.any(c.imag @ z)
    assert np.array_equal(z @ c.real, np.tile([15 / 16, -5 / 8, 15 / 16], 2))
    assert z @ c.real @ z == 125 / 32
    assert np.max(abs(gen @ z)) < 1e-14


def test_longer_joint_clock():
    data = tt.readings()[:, :, :16]
    a, b, h = (toeplitz(data[i, j]) for i, j in ((0, 0), (1, 1), (0, 1)))
    c = np.block([[a, h], [h.conj().T, b]])
    w, u = eigh(1j * c.imag, c.real)
    # Squared norm of iL on each coordinate in the real metric.
    v = np.sum(abs(w[:, None] * (u.conj().T @ c.real)) ** 2, axis=0)
    delta = tt.sweep(data[0, 0], data[0, 1])
    np.testing.assert_allclose(delta, np.diff(v)[[0, 8]], atol=1e-13, rtol=0)


def test_replay():
    out = tt.report()
    saved = json.loads(tt.OUT.read_text())
    values = out.pop("joint_sweep_edge_centre")
    targets = saved.pop("joint_sweep_edge_centre")
    assert out == saved
    assert values.keys() == targets.keys()
    for n, (edge, centre) in values.items():
        assert edge > 0.12 and abs(centre) < 1e-8
        np.testing.assert_allclose([edge, centre], targets[n], atol=2e-12, rtol=0)
    for re, im in out["residual_01"].values():
        assert abs(complex(re, im)) > 0.0026
