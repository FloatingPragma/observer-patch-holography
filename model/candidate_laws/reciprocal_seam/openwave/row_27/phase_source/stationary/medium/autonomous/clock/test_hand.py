"""Independent checks of phase preparation, stationarity and clock sensitivity."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.clock import (
    hand as h,
)

DATA = json.loads((h.HERE / "readings.json").read_bytes())


def test_exact_average_and_remote_direction():
    old = json.loads((h.a.HERE / "readings.json").read_bytes())
    H = np.asarray(old["spectrum"]["projected"])
    E, V = np.linalg.eigh(H)
    dephase = np.exp(-1j * np.outer(h.DELAYS, E))
    np.testing.assert_allclose(
        dephase.conj().T @ dephase / len(h.DELAYS), np.eye(3), atol=1e-13
    )
    Q = V.T @ np.diag([-1.0, 0.0, 1.0]) @ V
    p = np.diag([1.0, 0.0, 0.0])
    transfer = np.diag(2 * Q @ p @ Q - p @ Q @ Q - Q @ Q @ p)
    np.testing.assert_allclose(transfer, [-2 * h.A, 2 * h.A, 0.0], atol=1e-13)
    # Time-domain commutator independent of finite phase settings.
    C = np.array(
        [
            2 * np.sum(np.sin((E[None, :] - E[:, None]) * t) * Q**2 * transfer[:, None])
            for t in h.TIME
        ]
    )
    np.testing.assert_allclose(DATA["transfer"], C, atol=1e-13)
    for row in old["spectrum"]["lines"]:
        nu = row["frequency"]
        amp = np.linalg.solve(np.sin(np.outer([1, 2], [h.X, h.Y])), C[1:3])
        gaps = np.array([h.X, h.Y])
        np.testing.assert_allclose(
            amp @ (gaps / (gaps**2 - nu**2)), row["carrier_group"][0], atol=1e-13
        )


def test_positive_and_negative_controls():
    np.testing.assert_allclose(DATA["filter"], 0, atol=1e-12)
    angles = np.array([h.X, h.Y])
    basis = np.sin(np.outer(h.TIME, angles))
    for key, row in DATA["readings"].items():
        np.testing.assert_allclose(
            h.impulse(np.asarray(row["counts"])), basis @ row["fit"], atol=1e-13
        )
        if key == "quarter":
            continue
        # Both separate frequency shifts have nonzero independent signatures
        # when both lines are present in the reference.
        k = (
            -4
            * angles
            * np.sin(angles)
            * (np.cos(angles) - np.cos(angles[::-1]))
            * row["fit"]
        )
        response = basis[2:-2] * k
        np.testing.assert_allclose(
            response.sum(axis=1), row["control"]["limit"], atol=1e-13
        )
        assert abs(row["control"]["filter"][0]) > 0.39
        if key == "third":
            assert np.linalg.matrix_rank(response[:2]) == 2
        else:
            np.testing.assert_allclose(response[:, 1], 0, atol=1e-13)
            assert abs(response[0, 0]) > 0.67
