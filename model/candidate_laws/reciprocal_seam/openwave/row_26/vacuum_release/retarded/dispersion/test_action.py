"""Checks from the exchanges, the four paths and an explicit two-hand trial."""

import json
from pathlib import Path
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion import (
    action as a,
    marker,
    hands,
)

HERE = Path(__file__).resolve().parent


def test_opposite_routes_and_recoil():
    marker.verify_route()
    rates = marker.release()
    assert rates["edges"] == 37
    assert np.diff(rates["locations"]).item() == a.H
    for row in rates["recoil"]:
        k = a.H * row["k"]
        np.testing.assert_allclose(row["extra_work"], (1 - np.cos(k)) / 2, atol=1e-14)
        np.testing.assert_allclose(row["speed"], a.H * np.sin(k) / 2, atol=1e-14)
    assert marker.check_control((-0.42, 0.96), 2.115) < 1e-12


def density(x):
    return np.outer(x, x.conj())


def turn(G, x):
    return np.eye(len(G)) * np.cos(x / 2) + 1j * G * np.sin(x / 2)


def test_direct_velocity_vs_two_paths():
    # A synthetic bath with noncommuting arrival and emission, even in
    # the presence of mixed initial conditions and arbitrary recording phase.
    rng = np.random.default_rng(531)
    z = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    rho = z @ z.conj().T
    rho /= rho.trace()
    eye = np.eye(2)
    zero, one = np.diag([1, 0]), np.diag([0, 1])

    def contacts():
        u = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]
        return [u @ np.diag(p) @ u.conj().T for p in ([1, 1, -1, -1], [1, -1, 1, -1])]

    A, B = contacts(), contacts()
    d = -np.array([[np.trace(rho @ y @ x).imag / 4 for y in B] for x in A])
    first = np.kron(np.kron(zero, eye), A[0]) + np.kron(np.kron(one, eye), A[1])
    exchange = -np.array([[0, 1], [1, 0]]) / 2
    X = a.H * one
    speed = 1j * (exchange @ X - X @ exchange)
    for parity in (1, -1):
        second = np.kron(np.kron(eye, zero), B[::parity][0]) + np.kron(
            np.kron(eye, one), B[::parity][1]
        )
        for c in [0, 0.5, 1]:
            start = np.kron(np.kron(density(np.ones(2)) / 2, [[1, c], [c, 1]]), rho) / 2

            def measure(i, j):
                w = turn(second, j * np.pi / 2) @ turn(first, i * np.pi / 2)
                end = w @ start @ w.conj().T
                return np.trace(np.kron(np.kron(eye, speed), np.eye(4)) @ end).real

            contrast = sum(i * j * measure(i, j) / 4 for i in (1, -1) for j in (1, -1))
            np.testing.assert_allclose(
                contrast, parity * c * a.H / 2 * np.diff(d.sum(0))[0], atol=1e-14
            )


def test_kernel_against_four_explicit_histories():
    T = 256
    f = a.envelope(np.arange(T + 1), T)
    rng = np.random.default_rng(438)
    z = rng.normal(size=(2, T + 1)) / 10
    z[1, 0] = 0
    u, v, F = 0.03, -0.01, 0.967
    early, late, w = a.slots(T)
    value = sum(a.response(z, (u, v), late, early, w, F))
    quadrature = hands.contrasts(z, u, v, f)
    np.testing.assert_allclose(
        F**2 * quadrature[1:].imag.sum() / (8 * (f @ f)), value, atol=2e-12
    )


def test_predictions_and_limits():
    data = json.loads((HERE / "action.json").read_text())
    clocks = json.loads((HERE / "hands.json").read_text())
    assert len(data["extrapolated"]) == 3
    for t, rows in data["extrapolated"].items():
        assert len(rows) == 5
        for k, row in enumerate(rows):
            first, second = row["velocities"]
            assert first > 0 > second
            assert abs(first + second) < 1e-16
            assert abs(row["ratio_to_price"] - 1) < 1.4e-5
            assert abs(row["even_only"][0] / row["from_free_wave"][0] - 1) < 0.0032
            assert (
                abs(data["three"][t][k]["ratio_to_wave"] / row["ratio_to_wave"] - 1)
                < 1.3e-5
            )
            c = clocks[t][k]
            assert max(c["fraction"]) < 0
            np.testing.assert_allclose(c["velocity"], second, rtol=1e-7, atol=1e-19)
            assert abs((c["velocity"] + c["reversed"]) / 2) < 1e-16
    assert data["extrapolated"]["640"][0]["ratio_to_wave"] > 12
    assert abs(data["extrapolated"]["392"][-1]["ratio_to_wave"] - 1) < 0.007


def test_isolated_orders_and_gap():
    assert np.all(hands.charges().sum(1) == 0)
    d = a.drive
    assert np.array_equal(d.POINTS[:4], marker.k.PATH)
    for i in range(2):
        mean, half = d.orders(i)
        for sign in (-1, 1):
            assert any(
                np.array_equal(mean + sign * half, row) for row in hands.charges()
            )
    # Isotropic point electric price and fixed-axis phase have
    # different projections, but the same radial pole coefficient.
    D = np.sqrt(3) / 2 / (6 * np.pi * 18 * 1.5)
    np.testing.assert_allclose(D, 2 * a.C * a.K)
    np.testing.assert_allclose(4**4 * D**2 * np.pi / (128 * a.C**3), a.G)
