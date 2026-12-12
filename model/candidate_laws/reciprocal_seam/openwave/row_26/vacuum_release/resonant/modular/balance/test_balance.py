"""Independent checks of the monitor, spectral reader and adverse controls."""

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.balance import (
    measure as m,
)


def reduced():
    _, _, P, g, delta = m.source()
    return P, P.sum(axis=0) - 2 * m.EYE, g, delta


def test_quiet_port_and_contact_count():
    P, B, _, _ = reduced()
    for edge in P:
        # Four directed translations, four escapes, two quiet words.
        assert np.count_nonzero(edge - np.diag(edge.diagonal())) == 4
        assert abs(edge.trace() - 4) < 1e-12
        assert np.linalg.norm(edge - 0.5 * m.EYE, 2) <= 0.5 + 1e-14
    # Retain the input detector arm after an actual full pi exchange.
    # The active and inactive labels have a different potential offset.
    odd = np.array([[1, -1], [-1, 1]]) / 2
    for cost in [0, 8]:
        for h in [0.5, 0.1, 0.01]:
            V = expm(-1j * np.pi * (cost * np.eye(2) + odd))
            A = (1 - h / 2) * np.eye(2) + (h / 2) * V
            assert np.linalg.norm(A - (np.eye(2) - h * odd)) < 1e-13

    # Diagnostic for the reduced contact order. The released field
    # correction comes from the finite operator proof in README.
    for _, rho, t, rate in m.launches(B):
        if t:
            steps = 2048
            T = m.EYE.copy()
            for edge in P:
                T = (m.EYE - float(t) / steps * edge) @ T
            A = np.linalg.matrix_power(T, steps)
            assert np.linalg.norm(A @ A.T / 10 - rate * rho, 1) < 3e-5


def test_spectral_measure_and_sparse_law():
    _, B, g, delta = reduced()
    E, Q = np.linalg.eigh(B)
    rng = np.random.default_rng(m.SEED + 1)
    copies = [r for _, r, _, _ in m.launches(B)]
    for i in range(10):
        # Include unequal complex coefficients and a later free read.
        v = m.EYE[i] + (rng.normal() + 1j * rng.normal()) * m.EYE[(i + 1) % 10]
        v = expm(-1.7j * B) @ (v / np.linalg.norm(v))
        copies.append(np.outer(v, v.conj()))

    for j, rho in enumerate(copies):
        probs = np.diag(Q.conj().T @ rho @ Q).real
        for t in m.TIMES:
            c, a, b = m.reports(B, rho, t)
            spectral = probs @ np.exp(-2j * E * float(t))
            assert abs(c + 0.5j * (a - b) - spectral) < 2e-14
        if j >= len(copies) - 10:
            p, w = [], []
            line = []
            for gap in g:
                ids = np.abs(abs(2 * E) - gap) <= delta
                p.append(probs[ids].sum())
                w.append(-probs[ids] @ np.sign(E[ids]))
                line.append(2 * np.mean(abs(E[ids])))
            np.testing.assert_allclose(p, m.D / 5, atol=1e-14)
            # Test the collinearity using the simulated lines, with
            # the independent calibration solely for line assignment.
            y = np.array(line) * w / p
            x = np.square(line)
            assert abs(np.linalg.det(np.column_stack([np.ones(3), x, y]))) < 1e-13


def test_recorded_contrasts():
    d = m.experiment()
    assert m.matches(m.HERE / "readings.json", d)
    r = d["results"]
    assert r["parity_sign"]["stationary"] and not r["local_plus"]["stationary"]
    for name in ["local_plus", "parity_sign"]:
        a, b, c = r[name]["beta"]
        assert a[0] > b[1] and b[0] > c[1] > 0
    assert r["local_minus"]["beta"][0][1] < -2
    for name, k in zip(["uniform", "quiet_short", "quiet_long"], [0, 0.5, 1]):
        assert r[name]["stationary"]
        beta = r[name].get("beta_from_port", [0, 0])
        assert beta[0] <= k <= beta[1]
        for a, b in r[name]["beta"]:
            assert a < beta[0] <= beta[1] < b
    for item in r.values():
        a, b = item["internal_shift"]
        assert a < item["hand_shift"] < b
    a, b = d["opposite_sign_work"]
    assert 0.95 < a < 0.9620786 < 0.962094 < b < 0.98
