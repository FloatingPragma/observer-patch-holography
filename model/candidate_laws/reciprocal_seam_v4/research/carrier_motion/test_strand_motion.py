"""Checks of the terminal comparison and the interrupted histories."""

import json
from itertools import combinations

import numpy as np
import pytest

from . import strand_motion as m


def test_receipt():
    r = m.make()
    kept = json.loads((m.HERE / "strand_motion.json").read_text())
    assert kept["source"] == r["source"]
    assert kept["calibration"] == r["calibration"]
    for k, z in r["terminal_receivers"].items():
        assert z["hits"] == kept["terminal_receivers"][k]["hits"]
        assert sum(z["hits"]) >= 42445900 and z["bound"] > 0.1758
        assert z["triples"] == 1600 and z["all_triples"] == 2912
    assert r["simultaneous_error"] < 0.000491
    assert r["records"]["certified_histories"] == 109
    assert r["records"]["triple"]["lower"] > 0.158
    np.testing.assert_allclose(
        sum(r["exact_law_hits"]), r["unknown_orders"]["sharp_score"], atol=2e-13, rtol=0
    )
    assert r["unknown_orders"]["negative_control"] < 1.7


def test_direct_filtering():
    # Full vectors with separate projections. No order recorded at a stop.
    s, w, y, x = m.apparatus()
    p = 1
    state = x
    for i in m.WITNESS[1:]:
        state = m.unitary(s) @ state
        state[y != i] = 0
        q = np.linalg.norm(state)
        state /= q
        p *= q * q
    assert abs(p - 0.00390675976731684) < 2e-14
    hist, r = m.monitored(m.unitary(s), y, x, [1] * 3)
    assert abs(r[np.all(hist == m.WITNESS, axis=1)].item() - p) < 1e-15
    # Monitoring is experimentally detectable.
    j = next(i for i in range(30) if m.name(i) == "BD/AE")
    assert m.stops(9)[9, j] - sum(r[hist[:, 3] == j]) > 0.176
    assert len(np.unique(w, axis=0)) == 120


def test_native_and_wrong_opening():
    s, _, y, x = m.apparatus()
    # Check all four order choices with a different propagator from
    # interval arithmetic, including coherent combinations.
    idx = np.r_[np.flatnonzero(y == m.ZERO), np.flatnonzero(y == m.SWAP)]
    u = m.unitary(s)
    B = np.zeros((8, 8), complex)
    for t, g in zip(m.RETURNS, m.GROUPS, strict=True):
        where = np.array([i in g or m.REVERSE[i] in g for i in y])
        A = np.linalg.matrix_power(u, t)[where][:, idx]
        B += A.conj().T @ A
    assert np.linalg.eigvalsh(B[:4, :4]).min() > 2.41
    assert np.linalg.eigvalsh(B[4:, 4:]).min() > 2.38
    assert np.linalg.eigvalsh(B).min() < 1.68
    assert 2.529718 < (x[idx] @ B @ x[idx]).real < 2.529719


def test_sign_and_missing_arms():
    panels, _, _ = m.panels()
    for _, g, _, _, rows in panels:
        z = m.pulse(np.array(rows["squared_delays"]))
        np.testing.assert_allclose(z[m.REVERSE], -z)
        # Losing sign erases the exchange.
        assert abs(z[m.SWAP]) == abs(z[m.ZERO])
        assert m.locate(-z, z).tolist() == m.REVERSE.tolist()
        flat = g.copy()
        flat[:, :, 2] = 0
        with pytest.raises(ValueError, match="Plane"):
            m.check_groups(flat)
        with pytest.raises(ValueError, match="triple"):
            m.all_triples(flat)
        with pytest.raises(ValueError, match="Overlapping"):
            m.locate(z, np.zeros_like(z))
        with pytest.raises(ValueError, match="Off-scale"):
            m.locate(z + 1, z)


def test_geometry_without_chart_orientation():
    W, V, R = m.sites()[:, m.WITNESS]
    a, b = np.sqrt((1 - np.array([1, -1]) / np.sqrt(5)) / 2)
    h = np.sqrt(1 + 8 * b * b) / 2 - 0.5
    for path, d in [(W, a * b * h / 2), (V, a * b * h / 2), (R, 4 * a * b * h)]:
        # Reconstruct volume from only six squared distances per history.
        D = np.zeros((4, 4))
        for i, j in combinations(range(4), 2):
            D[i, j] = D[j, i] = np.sum((path[i] - path[j]) ** 2)
        G = 0.5 * (D[1:, 0, None] + D[None, 0, 1:] - D[1:, 1:])
        assert abs(np.linalg.det(G) - d * d) < 1e-12
    np.testing.assert_allclose(W[:2, :2], V[:2, :2], atol=1e-13)
    np.testing.assert_allclose(W[1] - W[0], V[0] - V[1], atol=1e-13)
    np.testing.assert_allclose(R[0], -R[1], atol=1e-13)
