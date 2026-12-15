"""Squeeze both canonical variables or fail the commutator test."""

import json

import numpy as np
from scipy.linalg import expm

from . import squeeze_cap as s


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)


def test_reference_and_receipt():
    k, sigma = s.thermal()
    assert s.report() == json.loads(s.OUT.read_bytes())
    close(s.F @ (s.WEIGHTS * s.F), 1)
    # Matrix coth in the canonical basis, independent of the spring eigensystem.
    iq = 1j * s.FORM
    u = expm(iq @ k)
    identity = np.eye(8)
    close(sigma, np.linalg.solve(u - identity, u + identity) @ iq / 2)
    assert np.linalg.eigvalsh(sigma + iq / 2)[0] > 0
    assert abs(sigma[2, 3]) > 0.1 and k[2, 3] == -0.5
    omega = np.sort(np.linalg.eigvals(iq @ k).real)[4:]
    free_log = -np.log(2 * np.sinh(omega / 2)).sum()
    close(s.entropy(sigma), free_log + np.trace(k @ sigma) / 2)


def test_both_signs_and_charge():
    k, sigma = s.thermal()
    x = np.r_[s.E, np.zeros(4)]
    p = np.r_[np.zeros(4), s.E]
    rim = np.eye(8)[[3, 7]]
    perp = np.r_[s.E[1], -s.E[0], np.zeros(6)]
    # The Heisenberg map from the symmetrized XP generator.
    tangent = s.FORM @ (np.outer(x, p) + np.outer(p, x))
    derivative = tangent @ sigma + sigma @ tangent.T
    first = s.shifts(derivative, k)
    close(first["modular"], 0)
    close(first["integrated"], 2 * x @ sigma @ x)
    assert first["integrated"] > 1
    for t in [-s.STEP, s.STEP]:
        u = s.squeeze(t)
        close(u, expm(t * tangent))
        close(u @ s.FORM @ u.T, s.FORM)
        close(x @ u, np.exp(t) * x)
        close(p @ u, np.exp(-t) * p)
        close(perp @ u, perp)
        close(rim @ u, rim)
        changed = u @ sigma @ u.T
        close(rim @ changed @ rim.T, rim @ sigma @ rim.T)
        close(s.entropy(changed), s.entropy(sigma))
        delta = s.shifts(changed - sigma, k)
        close(delta["integrated"], np.expm1(2 * t) * (x @ sigma @ x))
        assert delta["modular"] > 0.038
    # The two-sided finite difference approaches the analytic first variation.
    h = 1e-5
    a, b = s.squeeze(h), s.squeeze(-h)
    central = (a @ sigma @ a.T - b @ sigma @ b.T) / (2 * h)
    np.testing.assert_allclose(central, derivative, atol=3e-10, rtol=0)


def test_omitting_momentum():
    k, sigma = s.thermal()
    u = s.squeeze(s.STEP, False)
    close((u @ s.FORM @ u.T - s.FORM)[:4, 4:], np.expm1(s.STEP) * s.A)
    assert np.linalg.norm(u @ s.FORM @ u.T - s.FORM, 2) > 0.13
    close(
        (u @ sigma @ u.T)[:4, :4],
        (s.squeeze(s.STEP) @ sigma @ s.squeeze(s.STEP).T)[:4, :4],
    )
    assert s.E @ k[:4, :4] @ sigma[:4, :4] @ s.E > 1.20
