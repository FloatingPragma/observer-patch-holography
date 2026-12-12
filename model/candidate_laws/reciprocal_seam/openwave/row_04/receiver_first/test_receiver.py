"""Replay the individual electric couplings and test arbitrary, nonideal inputs."""

import json
from math import log

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_04.receiver_first import (
    measure as m,
)


def test_ordered_pulses():
    old, R, field, W, (a, b) = m.frame()
    # Ordering here is (q0,p0,...,q25,p25,Q,P,constant).
    J = np.kron(np.eye(27), [[0, 1], [-1, 0]])
    eye = np.eye(55)

    def vector(u):
        return np.stack((u.real, u.imag), axis=1).reshape(-1)

    def direct(u, lam=None, correct=True):
        A = eye[:-1].copy()
        for j, (_, w, z, gamma) in enumerate(
            m.gates(u, R, field, W, 3 if lam is None else 6)
        ):
            if j == 3:
                A[-2:] = (
                    -np.array([[lam.real, -lam.imag], [lam.imag, lam.real]]) @ A[-2:]
                )
            h = np.r_[np.zeros(52), z[-2:]]
            d = J @ h
            for t, coefficient in zip(m.SLOTS, w, strict=True):
                E = np.r_[
                    np.sqrt(2) * vector(np.conj(field * R ** (j * m.BLOCK + t))), 0, 0
                ]
                # Keep an arbitrary static offset as column 55.
                A += coefficient * (
                    np.outer(J @ E, h @ A) + np.outer(d, E @ A + eye[-1])
                )
            if correct:
                A -= gamma * np.outer(d, h @ A)
        return A

    data = json.loads(m.FILE.read_bytes())
    for j, u in enumerate(np.eye(26)):
        A = direct(u)
        B = eye[:-1].copy()
        B[-2:] = eye[2 * j : 2 * j + 2]
        B[2 * j : 2 * j + 2] = -eye[-3:-1]
        np.testing.assert_allclose(A, B, rtol=0, atol=2e-9)
        C = direct(u, correct=False)[-2:, :54]
        fail = 1 - 2 / np.sqrt(np.linalg.det(np.eye(2) + C @ C.T))
        assert abs(fail - data["uncorrected_vacuum"][j] / m.UNIT) < 1e-9
    for n in [0, old["half"], 262145]:
        for v in [a, b]:
            x = R**n * v
            y = R ** (-6 * m.BLOCK) * v
            u, lam = m.phase_gate(x, y)
            A = direct(u, lam)
            np.testing.assert_allclose(A[:, -1], 0, atol=1e-9)
            np.testing.assert_allclose(A[:, :54] @ A[:, :54].T, np.eye(54), atol=1e-9)
            np.testing.assert_allclose(
                A @ np.r_[vector(x), 2, 1, 3], np.r_[vector(y), -2, -1], atol=1e-9
            )


def test_product_sign_on_unspecified_input():
    # Single-line oscillator with the top levels left empty. Noncommuting
    # kicks make a wrong order, sign or missing half-kick distinguishable.
    n = 26
    create = np.diag(np.sqrt(np.arange(1, n)), -1)

    def D(z):
        return expm(z * create - z.conjugate() * create.T)

    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    zero = np.zeros((n, n))
    rng = np.random.default_rng(74)
    for theta in [0.7, -0.2]:
        x, d = 0.24 + 0.19j, 0.12 - 0.41j
        xi = d - x
        probe = np.block([[D(-xi / 2), zero], [zero, D(xi / 2)]])
        for _ in range(4):
            psi = rng.normal(size=(2, n)) + 1j * rng.normal(size=(2, n))
            psi[:, 5:] = 0
            psi /= np.linalg.norm(psi)
            state = np.array([probe @ np.tile(arm, 2) / np.sqrt(2) for arm in psi])

            def score(axis, turn):
                moved = (state[1].reshape(2, n) @ D(-d).T) * turn
                stay = state[0].reshape(2, n)
                blank = (stay + moved) / np.sqrt(2)
                other = (stay - moved) / np.sqrt(2)
                return (
                    np.vdot(blank, axis @ blank) - np.vdot(other, axis @ other)
                ).real

            u = np.exp(-1j * theta)
            score_total = score(X, u) - score(Y, -1j * u)
            exact = 2 * (u * np.vdot(psi[0], D(-x) @ psi[1])).real
            assert abs(score_total - exact) < 1e-12


def test_counts_and_controls():
    data = json.loads(m.FILE.read_bytes())
    assert data == m.run()
    count = data["tests"]
    assert count == 756
    N = data["trials"]
    eps = 28 * (1 - (0.01 / count) ** (1 / N))
    assert 1 - 16 * eps > data["address_both"] / m.UNIT > 0.9496
    goal = log(0.01 / count) / np.log1p(-0.05 * 0.0000768 / (4 * 28))
    assert goal <= data["radiation_trials"] < goal + 1
    for row in data["rows"]:
        assert all(a - b == m.UNIT for a, b in row["products"])
        assert row["late_min"] / m.UNIT > 0.000473
    assert min(data["uncorrected_vacuum"]) / m.UNIT > 0.000093
    assert min(min(item["reopen"]) for item in data["rows"]) < 0.9999 * m.UNIT


def test_with_residual_shears():
    # Feed meter offsets and arbitrary field inputs directly through
    # all three gates. Check the entire number transfer, including noise.
    from itertools import product

    q, p, Q, P = np.eye(4)
    for e, f, g in product((-0.001, 0, 0.001), repeat=3):
        Q1 = Q + q + e * P
        p1 = p - P
        q2 = q - Q1
        P2 = P + p1 - f * Q1
        measured = np.array([Q1 + q2 + g * P2, P2])
        kernel = np.array([[1 - g * f, g], [-f, 1]])
        expected = kernel @ [q, p - f * (Q + e * P)]
        np.testing.assert_allclose(measured, expected, atol=2e-15)
        assert abs(np.linalg.det(measured[:, :2]) - 1) < 1e-14
        vacuum = 2 / np.sqrt(np.linalg.det(measured @ measured.T + np.eye(2)))
        assert 1 - vacuum < 27 * 1e-6
    d = m.budget(756)
    assert d["shear_lower"][0] / m.UNIT > 0.944
    assert d["shear_lower"][1] / m.UNIT > 0.8806
    assert 9 + 12 * 0.4**2 + 0.4**4 < 12
