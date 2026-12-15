"""Independent Gauss check on the three bright modes, including a gain control."""

from itertools import combinations
import json

import numpy as np

from . import angular_sign as proof, exchange_form, spot_metric as m


def forms():
    raw = json.loads(exchange_form.OUT.read_bytes())

    def read(key):
        data = raw[key]
        return (np.array(data["real"]) + 1j * np.array(data["imag"])) / raw[
            "denominator"
        ]

    h = read("derivative")
    return read("initial") + h / 3, h


def scalar(k, turn):
    # Real isometry into six dimensions from the three positive modes.
    vals, u = np.linalg.eigh(k)
    x = m.CENTRE
    jets = np.vstack(
        (
            m.feature(x),
            np.column_stack((np.zeros(3), np.eye(3), 2 * x)),
            [0, 0, 0, 0, 1],
        )
    )
    z = jets @ m.settings() @ turn.T @ u[:, -3:].conj() * np.sqrt(vals[-3:])
    y = np.hstack((z.real, z.imag))
    y /= np.linalg.norm(y[0])
    j = y[1:4] - np.outer(y[1:4] @ y[0], y[0])
    inv = np.linalg.inv(j @ j.T)
    # After projection orthogonal to position and first derivatives, the only
    # Hessian of the unnormalized launch is 2 times the last row times δ_ij.
    normal = y[4] - (y[4] @ y[0]) * y[0] - y[4] @ j.T @ inv @ j
    return 6 + 4 * (normal @ normal) * (np.trace(inv) ** 2 - np.trace(inv @ inv))


def slope(k, h, t):
    eps = 1e-4
    return sum(
        w * scalar(k + step * eps * h, t)
        for w, step in ((1, -2), (-8, -1), (8, 1), (-1, 2))
    ) / (12 * eps)


def test_projected_gradient():
    k, h = forms()
    vals, u = np.linalg.eigh(k)
    assert vals[2] > 0.05 and np.min(np.diff(vals[2:])) > 0.15
    assert np.linalg.norm(h @ u[:, :2]) < 1e-14
    b = u[:, 2:]
    modes = [np.diag(row) for row in np.eye(3)]
    for i, j in combinations(range(3), 2):
        w = np.zeros((3, 3))
        w[i, j] = 1 / np.sqrt(2)
        modes.extend((w + w.T, 1j * (w - w.T)))
    coeff = b @ np.array(modes) @ b.conj().T
    dh = np.array([np.trace(c @ h).real for c in coeff])
    grad = np.array([slope(k, c, np.eye(5)) for c in coeff])
    centre = grad[:3] @ dh[:3]
    radius = np.linalg.norm(grad[3:]) * np.linalg.norm(dh[3:])
    saved = json.loads(proof.OUT.read_bytes())
    np.testing.assert_allclose(
        [centre, radius, grad @ dh],
        [saved[x] for x in ("centre", "radius", "pilot")],
        atol=1e-8,
        rtol=0,
    )
    assert 0.058 < centre - radius < centre + radius < 0.115
    # A fixed bright phase rotation and unequal gains in the invisible kernel.
    t = u @ np.diag([5, 0.25, 1j, -1, 1]) @ u.conj().T
    assert np.linalg.norm(t.conj().T @ k @ t - k) < 1e-14
    assert centre - radius < slope(k, h, t) < centre + radius


def test_five_normalized_columns_miss_differential_gain():
    k, h = forms()
    t = np.diag([1.0, 1.0, 1.0, 1.0, 4.0])
    basis = t / np.linalg.norm(t, axis=0)
    assert np.array_equal(basis.T @ basis, np.eye(5))
    assert np.array_equal(basis.T @ k @ basis, k)
    sixth = t @ np.ones(5)
    np.testing.assert_allclose(
        abs(basis.T @ sixth) ** 2 / (sixth @ sixth), [0.05] * 4 + [0.8]
    )
    np.testing.assert_allclose(
        [scalar(k + d * h, t) for d in (-1 / 6, 0, 1 / 6)],
        [6.5215851053, 6.5144722463, 6.5066754063],
        atol=1e-8,
        rtol=0,
    )
    assert abs(slope(k, h, t) + 0.04438506435) < 1e-8


def test_bright_basis_shortcut():
    # Test the alternative of preparing eigenmodes, checking scalar CD fractions
    # and orthogonality of bright columns, then two overlaps of their sum.
    k, h = forms()
    vals, u = np.linalg.eigh(k)
    b = u[:, 2:]
    for gain in (1, 10):
        t = np.eye(5) + (gain - 1) * np.outer(b[:, 0], b[:, 0].conj())
        basis = t @ u
        basis /= np.linalg.norm(basis, axis=0)
        np.testing.assert_allclose(
            np.diag(basis.conj().T @ k @ basis), vals, atol=1e-14
        )
        np.testing.assert_allclose(
            basis[:, 2:].conj().T @ basis[:, 2:], np.eye(3), atol=1e-14
        )
        mix = t @ b.sum(axis=1)
        frac = abs(basis[:, 3:].conj().T @ mix) ** 2 / np.linalg.norm(mix) ** 2
        np.testing.assert_allclose(frac, np.full(2, 1 / (gain**2 + 2)))
        if gain == 10:
            assert slope(k, h, t) < -0.0014
