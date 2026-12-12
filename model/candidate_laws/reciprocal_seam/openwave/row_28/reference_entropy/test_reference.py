"""Replay from detector counts and check the full 25-dimensional operator."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled import electric_audit
from model.candidate_laws.reciprocal_seam.openwave.row_28.reference_entropy import (
    measure as m,
)


def test_record():
    assert m.record() == json.loads((m.HERE / "record.json").read_bytes())


def operator():
    # Form each effect after the actual charge dephasing and pull it back.
    charts, words = electric_audit.operator_state_tables()
    blades = np.array(
        [np.asarray(b.evalf(), complex) for _, b in electric_audit.probe_blades()]
    )
    chart = charts[30]
    eye = np.eye(5)
    identity = eye.ravel()
    q = np.array([1, 1, 1, 0, -3])
    residual = q[:, None] - q
    s = np.zeros((25, 25), complex)
    for k, u in enumerate(chart.conj().T @ words[1:25:2] @ chart):
        p = (u[:3, :3] - np.eye(3)) / (np.exp(1j * np.pi / 6) - 1)
        b = np.zeros_like(eye, dtype=complex)
        b[:3, :3] = p + np.eye(3) * (7 - np.sqrt(3)) / (3 + np.sqrt(3))
        b -= np.trace(b) * eye / 5
        measured = sum(
            (
                float(m.real(w).mid) * blade
                for w, blade in zip(m.witness()[1][k], blades, strict=True)
            )
        )
        np.testing.assert_allclose(b, measured, atol=5e-13)
        x = np.outer(1j * b.ravel(), identity)
        effect = (x + x.conj().T) / 10
        for sign, unitary in ((1, u), (-1, u.conj().T)):
            for charge in np.unique(residual):
                turn = np.kron(np.where(residual == charge, unitary, 0), eye)
                s += sign * turn.conj().T @ effect @ turn / 12
    return s


def test_fidelity_witness_and_controls():
    s = operator()
    target = np.eye(5).ravel() / np.sqrt(5)
    np.testing.assert_allclose(s @ target, 0.4 * target, atol=1e-12)
    assert np.linalg.eigvalsh(s - 0.4 * np.outer(target, target)).max() < 1e-12
    # Removing coherence between blocks preserves every sharp joint probability.
    c = np.diag([1, 1, 1, 0, 0]).ravel() / np.sqrt(5)
    w = target - c
    mixed = np.outer(c, c) + np.outer(w, w)
    np.testing.assert_allclose(np.diag(mixed), target**2)
    assert abs(np.trace(s @ mixed) - 0.08) < 1e-12
    assert abs((c - w) @ s @ (c - w) + 0.24) < 1e-12


def test_detector_weights_independent_float_sum():
    m.iv.dps = 42
    y, _ = m.counts()
    coeff = np.array([[float(m.real(w).mid) for w in row] for row in m.witness()[1]])
    weights = np.stack([coeff, -coeff], axis=1).reshape(24, 24) / 12
    out = json.loads((m.HERE / "record.json").read_bytes())
    n = y[..., 0].astype(float)
    weighted = weights[None, :, :] * n.sum(axis=(1, 2), keepdims=True) / n.sum()
    for key, value in [
        ("score", (weighted * y[..., 2] / n).sum()),
        ("squared_ranges", (weighted**2 / n).sum()),
    ]:
        lo, hi = out[key]
        assert lo < value * 1e9 < hi
