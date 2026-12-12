"""Check the projected contact moment, gradient pulses and two independent calibrations."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.band_response import (
    read as m,
)

data = json.loads((m.HERE / "readings.json").read_bytes())


def comm(h, x):
    return h @ x - x @ h


def test_trace_sum_rule():
    H, Y, _ = m.operators()
    edges = np.array([[0, 1, 0], [1, 0, -1], [0, -1, 0]])
    Q = np.diag([-1, 0, 1])
    np.testing.assert_allclose(Y[0], -Q / 4 - m.F * edges / 8, atol=1e-14)
    np.testing.assert_allclose(Y[1], -m.F * np.sqrt(3) * edges / 8, atol=1e-14)
    E, V = np.linalg.eigh(H)
    curv = sum(comm(y, comm(H, y)) for y in Y)
    D = H - np.diag(H.diagonal())
    charged = (V.T @ D @ V).diagonal()
    direct = (V.T @ curv @ V).diagonal()
    rates = np.asarray(data["curvatures"])
    np.testing.assert_allclose(
        direct, (4 * rates[1] - rates[0]) / 3, atol=2e-14, rtol=0
    )
    for row in data["controls"]:
        c = np.array(row["weights"])
        np.testing.assert_allclose(c @ charged, row["inferred_D"], atol=3e-13, rtol=0)
    np.testing.assert_allclose(
        direct - direct[0],
        -3 * m.F**2 / 8 * (E - E[0]) + (2 * m.S**2 - 1) / 16 * (charged - charged[0]),
        atol=3e-14,
    )
    # The moment is odd. Each stationary level has zero mean and zero time derivative.
    for y in Y:
        for op in (y, comm(H, y), comm(H, comm(H, y))):
            np.testing.assert_allclose((V.T @ op @ V).diagonal(), 0, atol=1e-14)


def test_stationary_transfer_and_same_work():
    H, Y, _ = m.operators()
    E, V = np.linalg.eigh(H)
    Q = np.diag([-1.0, 0.0, 1.0])
    # Average over delay and six orientations.
    shift = -m.remote.ETA / 2 * comm(Q, comm(Q, np.outer(V[:, 0], V[:, 0])))
    p = np.diag(V.T @ shift @ V)
    curv = sum(comm(y, comm(H, y)) for y in Y)
    T = (V.T @ curv @ V).diagonal()
    result = data["stationary"]
    assert 0 < result["equal_work"]["tilt_inertia"] < result["receiver"]["tilt_inertia"]
    for key, q in [
        ("receiver", p),
        ("equal_work", (p @ E) / (E[2] - E[0]) * np.array([-1.0, 0.0, 1.0])),
    ]:
        np.testing.assert_allclose(q @ E, result["receiver"]["work"], rtol=1e-11)
        np.testing.assert_allclose(q @ T, result[key]["curvature"], rtol=1e-11)

        def recoil(x):
            prob = np.array([1.0, 0.0, 0.0]) + x * q
            return 2 * (prob @ E) ** 2 / (prob @ T)

        np.testing.assert_allclose(
            (recoil(0.01) - recoil(-0.01)) / 0.02,
            result[key]["tilt_inertia"],
            rtol=5e-10,
        )


def test_full_angular_sum():
    # Differentiate the integrated quadratic kernel before averaging either end.
    B = m.remote.AXES
    U = np.roll(B, -1, axis=0)
    for angle in (0, 0.18, 1.29):
        N = np.array([np.cos(angle), np.sin(angle)])
        L = np.array([-N[1], N[0]])
        A = np.zeros(2)
        for b, u in zip(B, U, strict=True):
            for a in B:
                P = (a @ N) * (b @ N)
                dP = (a @ L) * (b @ N) + (a @ N) * (b @ L)
                A += u * ((u @ N) * P**2 - 2 * (u @ L) * P * dP) / 18
        np.testing.assert_allclose(A, (5 * N - np.sqrt(3) * L) / 16, atol=5e-16)
    assert len(data["front"]["comparisons"]) == 10
    for row in data["front"]["comparisons"]:
        assert 0.47 < row["ratio"] < 0.95 and row["transverse"] > 0
