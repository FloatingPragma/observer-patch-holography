"""Independent one-copy covariance read, filtering and finite codes."""

import json
from math import acos, cos, sqrt
import numpy as np
from ..test_modular import distribution
from . import read as h


def test_replay():
    out = h.run()
    assert out == json.loads((h.HERE / "readings.json").read_text())
    for (i, j), c in zip(
        out["endpoint_test"]["pairs"],
        out["endpoint_test"]["blank_cross_moments"],
        strict=True,
    ):
        assert abs(cos((j - i) * acos(2 / 3)) - float(h.Q(c))) < 1e-14


def test_innovations():
    # On fresh repetitions of each one-source experiment evaluate
    # the exact joint entropy slope against the factorized blank code.
    blank = distribution(0)
    prob = np.exp(blank)
    source = json.loads((h.one.HERE / "readings.json").read_text())["source"]
    price = source["work"] / sqrt(5)
    for n, s in ((2, h.Q(1, 2)), (8, h.Q(2))):
        L = np.array(h.band(n, s), float)
        L[:, 1::2] /= sqrt(5)
        C = L @ L.T
        # Covariance from the unforced correlation and independent kicks.
        t = np.arange(n + 1)
        lag = t[:, None] - t[None, :]
        phi = acos(2 / 3)
        kicks = np.sin(np.maximum(lag, 0) * phi) / float(s)
        direct = (
            np.cos(lag * phi) + kicks @ kicks.T + np.diag([float(s) ** 2] * n + [0])
        )
        np.testing.assert_allclose(C, direct, atol=1e-12)
        M = np.linalg.solve(np.linalg.cholesky(direct), L)
        J = np.kron(np.eye(n + 1), np.array([[0, 1], [-1, 0]]))
        frame = np.vstack([M, M @ J])
        np.testing.assert_allclose(frame.T @ frame, np.eye(2 * n + 2), atol=1e-12)
        H = M[:, :2]
        U = np.linalg.qr(H)[0]
        signal = U.T @ H
        assert abs(np.sum(signal**2) - 1) < 1e-12
        tangent = 0
        for p, y, w in source["signed_centres"]:
            mu = [p + y, sqrt(5) * (y - p / 5)]
            for a in signal @ mu / sqrt(648 / sqrt(5)):
                q = np.exp(distribution(a))
                tangent -= float(h.Q(w)) * ((q + q[::-1]) / 2 - prob) @ blank
        assert abs(tangent - price) < 0.0001
