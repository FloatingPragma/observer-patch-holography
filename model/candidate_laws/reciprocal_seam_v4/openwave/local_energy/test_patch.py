"""Independent geometry, phase-space and transfer checks for the patch argument."""

import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from sympy import Rational
from ...runner import check
from ..joint_field.vacuum import modes, H, CHI
from . import patch


def test_replay_and_early_electric_controls():
    r = patch.read()
    check(r, json.loads(Path(patch.__file__).with_suffix(".json").read_bytes()))
    assert Rational(r["geometry"]["neighbour_det"]) == Rational(35201596, 1251851101875)
    assert r["geometry"]["bridges"] == [[0, 16], [12, 16], [17, 19], [45, 65]]
    assert r["conservative_gap"] > 0.0032
    # Use the first three probes and subtract at an unrelated late stop to
    # show no later response feeds the calibration.
    delta = json.loads((patch.HERE.parent / "influence/electric.json").read_bytes())[
        "response_changes"
    ]
    gram = patch.inverse(delta[:4])
    np.testing.assert_array_equal(gram, patch.inverse(delta))
    assert min(np.linalg.eigvalsh(gram)) > 0.00255
    # The blank response cannot identify either quadrature.
    assert not patch.inverse(np.zeros((4, 2, 2))).any()


def test_projection_cross_terms_and_free_rotation():
    # Independent electric singular axes. Use both nonorthogonal links.
    _, s, c, a, _, _, _, _, _ = modes()
    k = H**2 * (c / a) @ c.T
    select = np.eye(len(k))[:, s[:2]]
    x = select @ np.linalg.inv(np.linalg.cholesky(select.T @ k @ select).T)
    r = x.T @ k @ k @ x
    b = k @ x - x @ r
    np.testing.assert_allclose(x.T @ k @ b, 0, atol=1e-14)
    assert min(np.linalg.eigvalsh(b.T @ k @ b)) > 0
    kinv = np.linalg.pinv(k, hermitian=True)

    def q(y, mag):
        return y @ y + mag @ kinv @ mag - y @ mag

    rng = np.random.default_rng(102)
    for _ in range(10):
        y = rng.normal(size=len(k))
        mag = k @ rng.normal(size=len(k))
        e = x.T @ y
        t = e - x.T @ mag
        u = b.T @ y
        v = b.T @ mag
        inside = e @ e + t @ t - t @ (2 * e - r @ e) + (e + t) @ u - e @ v
        outside = q(y - k @ x @ e, mag - k @ x @ (e - t))
        np.testing.assert_allclose(inside + outside, q(y, mag), rtol=0, atol=2e-12)
        out = y + mag - k @ y
        np.testing.assert_allclose(x.T @ out, 2 * e - r @ e - t - u, rtol=0, atol=1e-13)
        np.testing.assert_allclose(x.T @ (out - mag + k @ y), e, rtol=0, atol=1e-13)


def test_general_conservative_phase_and_alternating_labels():
    # Simultaneous eigenvalues (A, B, C) and (A, C, B), with a
    # nonzero off-diagonal quadratic response and arbitrary baselines.
    rng = np.random.default_rng(4)
    a = np.array([[0.25, -0.125], [-0.125, 0.0625]])
    b, c = np.array([0.22, -0.19]), np.array([-0.5, 0.1])
    for _ in range(8):
        x, t, outer = rng.normal(size=(3, 2))

        def h(x, t, b, c):
            return x @ a @ t + x @ b + t @ c

        z = 2 * x - outer - t
        # Apply R0, then the conditional phase, then F. Classical first
        # moments suffice for this symmetric quadratic polynomial.
        ell = a @ x + c
        delta = 2 * t @ ell + ell @ ell - (2 * x - outer) @ ell
        np.testing.assert_allclose(
            delta + h(z - ell, x, c, b), h(x, t, b, c), rtol=0, atol=2e-14
        )


def test_general_blocks_preserve_uniform_and_fail_with_extra_input():
    # Tracing a field in a finite block example checks the final inference.
    rng = np.random.default_rng(32)

    def unit(n):
        return np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]

    def read(r):
        return np.trace(r.reshape(4, 5, 4, 5), axis1=1, axis2=3)

    joint = np.kron(np.eye(4) / 4, np.diag([1, 0, 0, 0, 0]))
    for _ in range(5):
        a, b = unit(2), unit(2)
        z = np.zeros((2, 2))
        r = np.block([[z, a], [b, z]])
        w = np.kron(np.diag([1, 1, 0, 0]), unit(5)) + np.kron(
            np.diag([0, 0, 1, 1]), unit(5)
        )
        u = w @ np.kron(r, np.eye(5))
        joint = u @ joint @ u.conj().T
        np.testing.assert_allclose(read(joint), np.eye(4) / 4, rtol=0, atol=1e-14)
    # An extra initialized two-valued word defeats the inference about a subsystem.
    ab = np.kron(np.eye(2) / 2, np.diag([1, 0]))
    swap = np.eye(4)[[0, 2, 1, 3]]
    np.testing.assert_array_equal((swap @ ab @ swap.T).diagonal(), [0.5, 0.5, 0, 0])


def test_wider_exchange_direct_number_basis():
    data = patch.resonance()
    _, _, _, _, _, _, _, rot, _ = modes()
    z = rot[0]
    raised = np.diag(np.sqrt([1, 2]), -1)
    face = np.diag([1, z.conjugate(), z.conjugate() ** 2])
    number = np.diag([0, 1, 2])
    occ = np.diag([1, 0, 0])
    total = np.kron(np.eye(3), number) + np.kron(occ, np.eye(3))
    v = np.kron(np.eye(3), np.array([[1], [0], [0]]))
    for i, tip in enumerate([1, 2, 1, 2]):
        a = np.zeros((3, 3))
        a[tip, 0] = 1
        x = np.kron(a, raised)
        contact = np.kron(np.eye(3), face) @ expm(-1j * pi / 4 * (x + x.T))
        np.testing.assert_allclose(
            contact.conj().T @ total @ contact, total, atol=1e-14, rtol=0
        )
        v = contact @ v
        row = data["visits"][i]
        assert abs(row["probability_10"] - np.linalg.norm(v[:3]) ** 2 / 3) < 1e-14
        assert abs(row["matter"] + row["field"] - z.imag / 3) < 1e-14
        if i == 0:
            channel = np.kron(np.eye(3), data["coefficient"] * (raised + raised.T))
            q = v @ np.array([[1, 1], [1j, -1j], [0, 0]]) / np.sqrt(2)
            pair = np.diag(q.conj().T @ channel @ q)
            assert abs(pair[0] - pair[1] - data["plus_minus"]) < 1e-14
    assert abs(CHI - 1 / 108) < 1e-16
