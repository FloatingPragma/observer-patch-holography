"""Checks with separate regional weights and a coherence missed by total work."""

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.stress import (
    measure as m,
)


def test_all_weights():
    _, _, _, H, P, S, _, _ = m.reconstruct()
    rng = np.random.default_rng(173)
    rho = rng.normal(size=(10, 10)) + 1j * rng.normal(size=(10, 10))
    rho = rho @ rho.conj().T
    rho /= rho.trace()
    W = rng.normal(size=10)
    op = np.einsum("i,ijk->jk", W, H)
    # Differentiate a signed exposure on an independent phase reference.
    angle = 1e-6
    coeff = -np.trace(rho @ expm(-1j * angle * op)).imag / angle
    estimate = np.trace(rho @ (W[:5] @ P.reshape(5, -1)).reshape(10, 10)).real
    estimate += np.trace(rho @ np.einsum("i,ijk->jk", W, S)).real
    assert abs(coeff - estimate) < 1e-7
    np.testing.assert_allclose(S.sum(0), 50 * m.EYE)


def test_conserved_energy_and_disjoint_current():
    _, _, edges, H, _, _, flow, _ = m.reconstruct()
    assert not set(edges[0]) & set(edges[2])
    a, b = H[0] - np.diag(H[0].diagonal()), H[2] - np.diag(H[2].diagonal())
    # One vacancy transfer and one lower transfer in either order.
    f1 = 2 * abs(a).max()
    f4 = 2 * abs(b[b != 0]).min()
    assert np.isclose(f4, f1**16)
    assert np.isclose(f1 * f4 / 4, np.linalg.norm(flow[0, 2], 2))
    K = H.sum(0)
    U = expm(-1j * K * 0.67)
    np.testing.assert_allclose(U.conj().T @ K @ U, K, atol=1e-11)
    h = 1e-6

    def read(t):
        V = expm(-1j * (K - 52 * m.EYE) * t)
        return V.conj().T @ H @ V

    np.testing.assert_allclose((read(h) - read(-h)) / (2 * h), flow.sum(1), atol=2e-8)


def test_unequal_weights():
    data = m.experiment()
    assert m.matches(m.HERE / "readings.json", data)
    t = data["trials"]
    assert t["first"]["work"] == t["rotated"]["work"]
    assert t["population"]["correction"] == -15.5
    for trial in t.values():
        assert (
            abs(
                trial["weighted"]
                - trial["correction"]
                - trial["weighted_entropy"] / m.BETA
            )
            < 1e-8
        )
        assert abs(trial["weighted"] - trial["finite_kick"]) < 0.001
