"""Check the trace identity, hidden pulses and an independent finite completion."""

import json
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_28.local_equilibrium import (
    measure as m,
)


def test_receipt():
    assert json.loads((m.HERE / "record.json").read_text()) == m.record()


def test_trace():
    y = np.array([1.0, 1.0, 1.5, 2.0, 2.5])
    for v in (np.eye(5)[:, :2], np.linalg.qr(np.arange(10).reshape(5, 2) + 1.0)[0]):
        a = v @ v.T
        for freq in (y, np.arcsin(y / 3)):

            def block(d):
                return v.T @ (d[:, None] * v)

            lhs = (
                np.trace(block(1 / y) @ block(freq * y) - block(y) @ block(freq / y))
                / 2
            )
            rhs = sum(
                a[i, j] ** 2
                * (y[i] ** 2 - y[j] ** 2)
                * (freq[i] - freq[j])
                / (4 * y[i] * y[j])
                for i in range(5)
                for j in range(5)
            )
            assert np.isclose(lhs, rhs)
            assert (rhs > 1e-8) == bool(np.linalg.norm(a * y - y[:, None] * a) > 1e-8)


def test_finite_control():
    cols, n, _ = m.cap.routes.survey.restore()
    edges = sorted({e for col in cols for e in col})
    c = np.array([[col.get(e, 0) for col in cols] for e in edges])
    z = c[c.sum(1) == 0] * np.sqrt(6 / np.array(n))
    eig, v = np.linalg.eigh(z.T @ z)
    assert abs(eig[0]) < 1e-12 and eig[1] > 0
    y = np.sqrt(eig[1:] * (1 - eig[1:] / 36))
    u = (v[0, 1:] - v[1, 1:]) / np.sqrt(2)
    w = (v[0, 1:] + v[1, 1:]) / np.sqrt(2)
    mu, var, _ = m.moments()
    assert np.isclose(u**2 @ y**2, float(mu)) and np.isclose(
        u**2 @ y**4, float(mu**2 + var)
    )
    r = u @ (u / y)
    h = u - w * ((u * y) @ w / ((w * y) @ w))
    d = h @ (h * y)
    eta = np.sqrt(d / r)
    k = np.sqrt(d * r)
    eps = np.log((k + 1) / (k - 1))
    # Minimum using the three constraints alone in weighted coordinates.
    a = np.stack([u, u * y, w * y])
    x = np.linalg.lstsq(a / np.sqrt(y), [1, eta, 0], rcond=None)[0] / np.sqrt(y)
    np.testing.assert_allclose(x, (h + eta * u / y) / (1 + k), atol=1e-12)
    p = y * x
    assert np.isclose(x @ p, 2 * eta / (1 + k))
    for freq in (y, np.arcsin(y / 3)):
        local = eta**2 * (u**2 @ (freq / y)) / (u**2 @ (freq * y))
        assert local < 0.984895910
        beta = eps * eta / (x**2 @ (freq * y))
        assert np.isclose(beta, eps * eta / (p**2 @ (freq / y)))
        assert np.isclose(beta, eps * (1 + k) / 2 / (freq @ (x * p) / (x @ p)))
    assert beta > 3.83440999
    # Identical cap means and centre, larger full-packet occupation.
    extra = np.linalg.svd(a, full_matrices=True)[2][-1]
    np.testing.assert_allclose(a @ (x + extra), [1, eta, 0], atol=1e-12)
    assert (x + extra) @ (y * (x + extra)) > x @ p
