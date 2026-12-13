"""Cross-check the shape estimate, the unobserved settings and the ambiguity."""

import json
import numpy as np
from . import read as r


def test_replay_and_independent_detector():
    data = r.run()
    assert data == json.loads((r.HERE / "readings.json").read_text())
    assert set(data["spin_blades"]).isdisjoint(data["real_blades"])
    H, _ = r.cover.load()
    raw = H[31][:, data["real_blades"]]
    fg = raw[::2, :, 2] / raw[::2, :, 0]
    bg = raw[1::2, :, 2] / raw[1::2, :, 0]
    np.testing.assert_allclose(fg - bg, data["held"], atol=5.1e-8)
    # An alternative computation of the conditional test via projection
    # on the complement of the competing one-dimensional mean family.
    a = raw[::2, :, 0]
    b = raw[1::2, :, 0]
    w = np.sqrt(a * b / (a + b))
    for label, other in data["alternatives"].items():
        row = (w * other).ravel()
        P = np.eye(len(row)) - np.outer(row, row) / (row @ row)
        u = P @ (w * data["predicted"]).ravel()
        y = (w * (fg - bg)).ravel()
        pos = (u @ y) / (u @ u)
        assert abs(pos - data["comparison"][label]["position"]) < 1.0e-5


def test_separate_unknown_calibrations():
    # Four independent orthonormal triples with unequal positive gains.
    rng = np.random.default_rng(88)
    v = np.vstack([np.linalg.qr(rng.normal(size=(3, 3)))[0] for _ in range(4)])
    gains = np.linspace(0.6, 1.4, 12)
    w = 1 / gains
    x = (v @ rng.normal(size=(3, 3))) * gains[:, None]
    q = r.predict(v) * gains[:, None]
    b = rng.normal(size=(5, 5))
    assert np.linalg.matrix_rank(q @ b) == 5
    np.testing.assert_allclose(w @ (q @ b), 0, atol=1e-14)
    z, _ = r.shape(x, w)
    np.testing.assert_allclose(z @ z.T, v @ v.T, atol=1e-12)
    broken = x.copy()
    broken[0] *= 2
    y, _ = r.shape(broken, w)
    assert np.max(abs(y @ y.T - v @ v.T)) > 0.05
    T = r.tensor(r.predict(v))
    np.testing.assert_allclose(
        T, r.GAIN * (v[:, :, None] * v[:, None, :] - np.eye(3) / 3), atol=1e-13
    )


def test_archive_invariance():
    H, _ = r.cover.load()
    q, _ = r.signed(H[30])
    x = np.array(r.cover.sample(H[30] + H[31])[0], float)
    a = np.array([[2, -1, 0], [1, 1, 2], [0, 1, -1]])
    b = np.eye(5) + np.diag([0.5, -2, 1, 0.5], 1)
    qb = q @ b
    w = np.ones(12) - qb @ np.linalg.lstsq(qb, np.ones(12), rcond=None)[0]
    v, _ = r.shape(x, r.weights(H[30]))
    z, _ = r.shape(x @ a, w)
    np.testing.assert_allclose(v @ v.T, z @ z.T, atol=1e-12)
    assert abs(sum(r.areas(v)) - sum(r.areas(r.unit(x * [2, 1, 1])))) < 1.0e-12


def test_ambiguity_without_shared_gains():
    # Six undirected lines with a positive tensor dependence. The
    # anisotropic alternative reproduces both panels if their gains split.
    base = np.array(
        [[1, 1, 0], [1, -1, 0], [1, 0, 1], [1, 0, -1], [0, 1, 1], [0, 1, -1]], float
    ) / np.sqrt(2)
    x = np.vstack((base, -base))
    D = np.diag([1.2, 1.0, 1.0])
    y = r.unit(x @ D)
    spin_gain = np.linalg.norm(x @ D, axis=1)
    np.testing.assert_allclose(
        spin_gain[:, None] * (y @ np.linalg.inv(D)), x, atol=1e-12
    )
    real_gain = np.array([1, 1, 1, 1, 94 / 61, 94 / 61] * 2)
    coded = r.predict(y) * real_gain[:, None]
    assert np.linalg.matrix_rank(coded) == 5
    B = np.linalg.lstsq(coded, r.predict(x), rcond=None)[0]
    assert np.linalg.matrix_rank(B) == 5
    np.testing.assert_allclose(coded @ B, r.predict(x), atol=1e-12)
    assert abs(x[0] @ x[1]) < 1.0e-14 and abs(y[0] @ y[1] - 11 / 61) < 1.0e-14
