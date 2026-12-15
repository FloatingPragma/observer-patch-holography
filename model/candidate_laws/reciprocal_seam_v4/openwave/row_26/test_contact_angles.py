"""Recover individual exchange angles on copies, including altered interactions."""

import json

import numpy as np
from scipy.sparse import eye

from . import contact_angles as m

DATA = json.loads(m.OUT.read_bytes())


def test_each_link_and_spectator_on_all_six_holders():
    # Independent sparse permutations. Test the full operators, including
    # all unobserved seats. No assumption about the incoming colour mixture.
    identity = eye(729, format="csr")
    words = np.arange(729).reshape((3,) * 6)

    def swap(a, b):
        return identity[words.swapaxes(a, b).ravel()]

    for edge, (a, b, *neighbours) in enumerate(m.SITES):
        s = swap(a, b)
        k = 0 * s
        ell = 0j * s
        for j in neighbours:
            v = swap(a, j)
            w = s @ v
            assert (w @ w @ w - identity).nnz == 0
            k = k + (swap(b, j) - v) / 4
            ell = ell + 0.25j * (w - w.T)
        assert (ell - 1j * k @ s).nnz == 0
        z = k + 1j * ell
        assert z.nnz > 0 and z.diagonal().sum() == 0
        for i in range(edge % 2, 5, 2):
            t = swap(i, i + 1)
            if i == edge:
                u = (identity + 1j * t) / (1 + 1j)
                assert (u.conjugate().T @ z @ u + 1j * z).nnz == 0
            else:
                assert (t @ z - z @ t).nnz == 0


def test_angle_inversion_and_visibility():
    actual = m.report()
    assert DATA["scale"] == m.UNIT
    assert DATA["chart"] == actual["chart"]
    assert DATA["stops"] == ["before", "native", "half_target", "other_changed"]
    assert DATA["columns"] == actual["columns"]
    for i, (x, y, sites) in enumerate(
        zip(DATA["records"], actual["records"], m.SITES, strict=True)
    ):
        assert x["sites"] == y["sites"] == list(sites)
        assert (
            x["tests"].keys() == y["tests"].keys() == {"reference", "sum", "difference"}
        )
        for arm, stored in x["tests"].items():
            np.testing.assert_allclose(stored, y["tests"][arm], atol=2, rtol=0)
            trial = np.array(stored) / m.UNIT
            assert trial.min() >= 0 and trial.max() <= 1
            np.testing.assert_allclose(
                trial[:, :, 2:].sum(axis=2), 1, atol=2e-11, rtol=0
            )
            z = np.array([m.signal(t) for t in trial])
            # Decode directly from the signed counts, independent of the FFT.
            a, b, _, p1, p2 = trial.transpose(2, 0, 1)
            np.testing.assert_allclose(
                z,
                (b - a + 1j * np.sqrt(3) * (p2 - p1) / 4).sum(axis=1),
                atol=1e-14,
                rtol=0,
            )
            assert abs(z[0]) > 0.016
            assert (z[0].imag if i < 2 else z[0].real) < -0.0081
            np.testing.assert_allclose(np.abs(z), abs(z[0]), atol=6e-11, rtol=0)
            angles = -np.angle(z[1:] / z[0]) / 2
            np.testing.assert_allclose(
                angles, np.pi * np.array([1 / 4, 1 / 8, 1 / 4]), rtol=0, atol=3e-9
            )
            if arm == "reference":
                assert abs(z[0].real - z[0].imag) < 3e-11 and abs(z[0].real) > 0.03245
            if len(sites) == 3:
                assert stored[1] == stored[3]
