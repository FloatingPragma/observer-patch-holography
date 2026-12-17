"""Independent unit-three-sphere constraint check for the canonical scalar."""

import hashlib
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

import numpy as np


def scalar_terms(m):
    """Coefficients of z**i s**j in w₂ for m = |u|²."""
    return {
        (0, 0): (299 * m * m - 850 * m + 495) * Q(1, 88200),
        (2, 0): -(7 * m - 5) * Q(1, 2100),
        (0, 2): -(89 * m * m - 430 * m + 285) * Q(1, 29400),
        (4, 0): -Q(1, 840),
        (2, 2): (7 * m - 5) * Q(1, 420),
        (4, 2): -Q(3, 40),
    }


def vector_terms(m):
    """W₂ = A grad z + B grad s, orthogonal to the ten conformal fields."""
    return {
        (0, 0): Q(123, 7168) * m - Q(3, 560),
        (2, 2): -Q(139, 1344),
        (0, 2): Q(11, 840) - Q(5, 128) * m,
        (2, 0): -Q(41, 2688),
    }, {
        (3, 1): -Q(25, 672),
        (1, 1): Q(23, 1344) * m - Q(13, 420),
    }


def tau_coeff(m):
    """Multiplier of z in the trace at order two."""
    return (8 - 57 * m) * Q(1, 336)


def tau_correction(m):
    """Fourth-order multiplier divided formally by the order-two multiplier."""
    return -(969 * m * m - 3156 * m + 1648) * Q(1, 94080)


def polynomial(terms, z, s):
    if isinstance(z, np.ndarray):
        return sum(float(a) * z**i * s**j for (i, j), a in terms.items())
    return sum(a * z**i * s**j for (i, j), a in terms.items())


def sphere(n=8):
    """Normalized quadrature using two independently integrated circle phases."""
    x, weights = np.polynomial.legendre.leggauss(n)
    q, a, b = np.meshgrid(
        (x + 1) / 2, *(2 * np.pi * np.arange(2 * n) / (2 * n),) * 2, indexing="ij"
    )
    y = np.stack(
        [
            np.sqrt(q) * np.cos(a),
            np.sqrt(q) * np.sin(a),
            np.sqrt(1 - q) * np.cos(b),
            np.sqrt(1 - q) * np.sin(b),
        ],
        axis=-1,
    )
    return y.reshape(-1, 4), np.repeat(weights / 2 / (2 * n) ** 2, (2 * n) ** 2)


def moments(u, eps=0.0):
    """Project the actual tangent current. Use trial w = 1 + eps² w₂ in the Gram."""
    y, w = sphere(20 if eps else 8)
    a = np.r_[np.asarray(u, dtype=float), 0.0]
    m = a @ a
    s, z = y[:, 3], y @ a
    c = (m - 1) / 7
    ds = np.eye(4)[3] - s[:, None] * y
    dz = a - z[:, None] * y
    grad = (z * z - c)[:, None] * ds + (2 * s * z)[:, None] * dz
    current = (2 * s * z)[:, None] * grad
    # The first four generators are tangent projections of the coordinate axes.
    # The last six generate rotations in the respective coordinate two-planes.
    conformal = np.eye(4) - y[:, :, None] * y[:, None, :]
    rotations = np.stack(
        [
            y[:, i, None] * np.eye(4)[j] - y[:, j, None] * np.eye(4)[i]
            for i, j in combinations(range(4), 2)
        ],
        axis=1,
    )
    fields = np.concatenate((conformal, rotations), axis=1)
    forcing = np.einsum("n,nij,nj->i", w, fields, current)
    trial = 1 + eps**2 * polynomial(scalar_terms(m), z, s)
    gram = np.einsum("n,nij,nkj->ik", w * trial**6, fields, conformal)
    trace = -1.5 * np.linalg.solve(gram[:4], forcing[:4])
    A, B = vector_terms(m)
    vector = polynomial(A, z, s)[:, None] * dz + polynomial(B, z, s)[:, None] * ds
    gauge = np.einsum("n,nij,nj->i", w, fields, vector)
    return forcing, trace, forcing + 2 * gram @ trace / 3, gauge


def verify():
    for u in ((0.6, 0.8, 0), (0, 0, 0), (0.2, -0.12, 0.39), (np.sqrt(8 / 57), 0, 0)):
        m = np.dot(u, u)
        rhs, trace, residual, gauge = moments(u)
        exact = float(tau_coeff(m)) * np.r_[u, 0.0]
        np.testing.assert_allclose(
            rhs, np.r_[-exact / 2, np.zeros(6)], atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(trace, exact, atol=1e-14, rtol=0)
        assert max(np.max(abs(residual)), np.max(abs(gauge))) < 1e-14
        print(u, "current", np.round(rhs, 8), "trace", np.round(trace, 8))


def product(x, y):
    values = [a * b for a in x for b in y]
    return np.array([min(values), max(values)])


def registered():
    """Recount pole contrasts to predict the first even coefficient of local expansion."""
    root = Path(__file__).resolve().parent.parent
    source = (root / "receipt.json").read_bytes()
    assert (
        hashlib.sha256(source).hexdigest()
        == "3cae047a86aec43f59b5aa08b6569e6b0d7dee2cfd989fed06877f9d3bf3121a"
    )
    data = json.loads(source)
    manifest = (
        root / "../../../../../cloud/receipts/level202-r13952/manifest.json"
    ).read_bytes()
    assert hashlib.sha256(manifest).hexdigest() == data["manifest"]
    normals = [[1, 0, 0, 0]] + [
        [1.25, *vec]
        for vec in (
            0.75 * np.repeat(np.eye(3), 2, axis=0) * np.tile([1, -1], 3)[:, None]
        )
    ]
    result = {}
    for name in ("ray", "mixture"):
        rows = []
        for j, f in enumerate(data[name]["frames"][:7]):
            assert list(map(Q, f["normal"])) == normals[j]
            n = f["trials_per_cell"]
            gain = float(Q(f["gain"]))
            a, b, c, x, y, z, t = f["spatial" if j == 0 else "second_bank"][0]
            assert a + b + c + x + y + z + t == n
            h = 108 / gain**2
            peak = min(1, gain * (1 if j == 0 else 2))
            rows.append((h * (a + x - b - y) / n, (h * peak) ** 2 / n, 2 * h / n))
        means, var, caps = np.array(rows).T
        intervals = []
        for v in (np.eye(7)[0], np.array([0, 1, -1, 1, -1, -1, 1]) * 7 / 60):
            err = np.sqrt(60 * (v * v) @ var) + 20 * np.max(abs(v) * caps)
            intervals.append(v @ means + np.array([-err, err]))
        m, z = intervals
        m = np.clip(m, 0, 1)
        z2 = np.array([0 if z[0] <= 0 <= z[1] else min(z * z), max(z * z)])
        canonical = product((8 - 57 * m[::-1]) / 336, z)
        # Observer trim from g_obs = exp(-phi/2) g_hat at the same time slice.
        trim = product(-3 / 8 * (109 / 256) * (z2 - (m[::-1] - 1) / 7), z)
        result[name] = {
            "m": m,
            "z": z,
            "canonical": canonical,
            "observed": canonical + trim,
            "without_trace": trim,
        }
    return result


if __name__ == "__main__":
    verify()
    for key, table in registered().items():
        print(key, table)
