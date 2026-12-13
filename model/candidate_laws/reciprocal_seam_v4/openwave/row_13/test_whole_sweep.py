"""Check the integer margins and an independent native floating propagation."""

from fractions import Fraction as R
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.sparse import eye, kron

from . import whole_sweep as f

DATA = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_replay():
    assert f.read() == DATA


def test_grid_error():
    # Horner cost + Hermitian Taylor remainder + final grid floor.
    assert f.PI < R(3141592653589793238 * f.F, 10**18)
    assert f.PI + 2 > R(3141592653589793239 * f.F, 10**18)
    assert R(25 + 55 * 8, f.F) + R(4**37, factorial(37)) + R(8, f.Q) < R(1, 10**8)
    # mul floors one real and one imaginary component per entry.
    assert 2 * 12600 * 360 < 3020**2 and 2 * 360**2 < 510**2
    layer = R(101, 100 * 10**8) + R(3020, f.Q)
    small = R(510, f.Q)
    e = 13 * layer + 4 * small
    assert e < R(45, 10**6)
    two = 2 * e + e**2 + small
    gram = 2 * two + two**2 + 2 * small + R(1, f.Q) + R(1, 10**5)
    assert gram < R(2, 10000)
    assert 2 * 12600 * (2 * f.Q // 4096) ** 2 < 2**63
    assert 4 * f.Q**2 < 2**63
    assert R(692, 1000) < R(832, 1000) ** 2


def test_native():
    # Independent calibrated propagation, in the existing colour basis.
    for name in ("N", "P"):
        data = f.guide(name)
        w = data[0]
        g = f.a.c.Positive(data)
        even = np.eye(5)
        for j in (0, 2, 4):
            even = even @ (np.eye(5) + g.signs[j]) / 2
        ray = np.linalg.eigh(even)[1][:, -1]
        idx = f.select(w) // 5
        bank = kron(eye(len(w), format="csr")[:, idx], ray[:, None], format="csr")
        live = [g.layer(row) for row in f.s.LAYERS]
        visits = [bank.T @ (u @ bank) for u in live]
        for j, result in enumerate(DATA[name]):
            x = y = bank
            for k in range(4):
                x = live[(j + k) % 4] @ x
                y = live[(j - 1 - k) % 4].conj().T @ y
            q = bank.T @ x
            for key, z in [("one", q), ("twice", q @ q), ("free", y.conj().T @ x)]:
                assert abs(np.linalg.norm(z.toarray(), 2) ** 2 - result[key]) < 1e-6

        # Repeat the same successful order at D, A, B, C, then test the
        # opposite vacancy. Switching off link 4 keeps all these rates zero.
        for j in range(3):
            block = slice(120 * j, 120 * (j + 1))
            b = bank[:, block]
            forward = b
            for k in (3, 0, 1):
                forward = b @ (b.T @ (live[k] @ forward))
            r = b.T @ (live[2] @ forward)
            null = b.T @ (g.layer((8, 0)) @ forward)
            h = (w[idx[block]] == 0).argmax(1)
            for hole in (4, 5):

                def cross(x):
                    return x[h == 9 - hole][:, h == hole].toarray()

                assert np.linalg.norm(cross(null)) < 1e-13
                v = cross(r)
                vals = np.linalg.eigvalsh(v.conj().T @ v)
                bounds = DATA[name][3]["reverse"][2 * j + hole - 4]
                np.testing.assert_allclose(vals[[0, -1]], bounds, atol=1e-6, rtol=0)

        # A whole sweep CAN have probability one. Resolve the initial centre
        # instead and observe the loss of the interference needed for this.
        minority, other = (4, 5) if name == "N" else (5, 4)
        word = [1, 1, minority, 0, 1, 1, other, other, 1, 1]
        row = np.flatnonzero((w[idx] == word).all(1)).item()
        assert row < 120
        _, _, c, d = live
        launch = c.conj().T @ (d.conj().T @ bank[:, row])
        x = (bank.T @ launch).toarray().ravel()
        assert np.linalg.norm(x[:120]) > 1 - 1e-12
        centre4 = (w[idx] == 0).argmax(1) > 4

        def keep(z):
            for k in (2, 3, 0, 1):
                z = visits[k] @ z
            return np.linalg.norm(z[:120]) ** 2

        assert keep(x) > 1 - 1e-12
        assert 0.812 < keep(x * centre4) + keep(x * ~centre4) < 0.814
