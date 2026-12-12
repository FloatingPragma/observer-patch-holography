"""Direct finite extensions, lag reconstruction and nulls."""

import json
import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.restriction.band import (
    read as m,
)


def test_replay_and_source():
    saved = json.loads((m.chart.HERE / "readings.json").read_bytes())
    assert m.run() == saved
    assert saved["owners_checked"] == 861
    assert saved["surveys"][-1]["faces"] == 163


def test_corrupted_proposal_fails(monkeypatch):
    # A positive Gram matrix alone is insufficient.
    _, mass, B, D = m.chart.chart(depth=4)
    original = np.linalg.eigh

    def wrong(matrix):
        lam, U = original(matrix)
        return lam * 1.001, U

    monkeypatch.setattr(np.linalg, "eigh", wrong)
    with pytest.raises(AssertionError):
        m.maps(mass, B, D)


def slopes(M):
    lam, U = np.linalg.eigh(M)
    lam = np.maximum(0, lam)
    theta = np.arccos(1 - lam / 18)
    V = np.column_stack([U[0], (lam - 6) * U[0]])
    f = np.sqrt(lam / (1 - lam / 36))
    H = V.T @ ((lam * f)[:, None] * V)
    J = V.T @ (((1 - lam / 36) * f)[:, None] * V)
    F = V.T @ (lam[:, None] * V)
    # Only a single flux contact and lags 0,1,2,3 enter this inversion.
    a, b, c, d = [(U[0] ** 2) @ (f * np.cos(j * theta)) for j in range(4)]
    y, z, w = (
        18 * (a - b),
        162 * (3 * a - 4 * b + c),
        1458 * (10 * a - 15 * b + 6 * c - d),
    )

    def moment(r, s, t):
        return np.array([[r, s - 6 * r], [s - 6 * r, t - 12 * s + 36 * r]])

    np.testing.assert_allclose(H, moment(y, z, w), atol=1e-10)
    np.testing.assert_allclose(J, moment(a, y, z) - H / 36, atol=1e-10)
    # Integrate in the raw timestamp basis instead of splitting off a
    # centre or diagonalizing a symplectic covariance.
    omega = np.block([[0 * F, F], [-F, 0 * F]])
    cov = np.block([[H, H * 0], [H * 0, J]])
    delta = np.diag([36 / np.sqrt(5), 0, np.sqrt(5), 0])
    p, q, r, s = np.eye(4)
    now = r + p / 6
    later = now - p / 3
    extra = s + q / 6
    earlier = 4 * now / 3 - extra / 9 - later
    last = 4 * later / 3 - (extra - q / 3) / 9 - now
    rows = np.stack([now, later, earlier, last])
    from scipy.integrate import quad

    prices = []
    for n in [2, 3, 4]:
        P = rows[:n]

        def integrand(t):
            return (
                np.trace(
                    np.linalg.solve(P @ (cov + 1j * t * omega) @ P.T, P @ delta @ P.T)
                ).real
                / 2
            )

        amount, error = quad(integrand, 0.0, 1.0, epsabs=1e-9)
        assert error < 1e-6
        prices.append(amount)
    return np.array(prices)


def test_raw_flux_windows():
    _, h, B, D = m.chart.chart()
    for split in (1, 2, 9):
        # Close the exposed edges on fresh auxiliary vertices of
        # sufficient area. This is a covariance control only.
        W = np.zeros((len(B), split))
        for k, i in enumerate(np.repeat(np.arange(len(B)), D)):
            W[i, k % split] += 1
        v = W.sum(axis=0)
        mass = np.sqrt([*h, *np.ceil(v / 6)])
        T = np.block([[B + np.diag(D), -W], [-W.T, np.diag(v)]])
        x, y, z = slopes(T / np.outer(mass, mass))
        assert 2.709 < x < 2.719 and 4.284 < y < 4.351 and 5.939 < z < 6.293
        # Predict the outer charge from the first two, permitting a
        # fixed arbitrary delay and signed second moment.
        a = np.pi * np.arccos(2 / 3) / 2
        t = (y - a) / (x - y + 2 * a)
        expect = (t * x + 4 * a * (t + 1)) / (t + 2)
        assert t > 0 and z > expect + 0.07


def test_synthetic_diamonds():
    for k in [-2, 0, 2]:
        a = np.pi * np.arccos(2 / 3) / 2
        x, y, z = [a * u + k / u for u in [3, 4, 5]]
        t = (y - a) / (x - y + 2 * a)
        assert abs(t - 3) < 1e-12
        assert abs((t * x + 4 * a * (t + 1)) / (t + 2) - z) < 1e-12
