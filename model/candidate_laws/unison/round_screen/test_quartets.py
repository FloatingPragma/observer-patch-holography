"""Independent impulse, noise propagation, and 4804 replay."""

import numpy as np

from . import quartets


def test_forced_recurrence_and_feedback_noise():
    # The first and final half-kicks use distinct disturbances. Each channel
    # is a column so the whitened covariance is checked without Monte Carlo.
    h, s = quartets.bands.H, quartets.bands.S
    T = 17
    k = 0.63
    theta = 2 * np.arcsin(h * np.sqrt(k) / 2)
    eye = np.eye(4 * T + 2)
    p, x = eye[-2], eye[-1]
    reports, forces = [], []
    for j in range(T):
        u, v, w, z = eye[4 * j : 4 * j + 4]
        f = np.zeros_like(p) if not reports else 0.05 * reports[-1]
        p = p - h * k * x / 2 + np.sqrt(s * k / 4) * u + f
        reports.append(p + v / np.sqrt(2 * s))
        forces.append(f)
        x = x + h * p + np.sqrt(s / 2) * w
        p = p - h * k * x / 2 + np.sqrt(s * k / 4) * z
    residual = quartets.recurrence(theta, np.array(reports), np.array(forces))
    np.testing.assert_allclose(residual[:, -2:], 0, atol=1e-13)
    np.testing.assert_allclose(residual @ residual.T, np.eye(T - 2), atol=1e-12)


def test_multi_pulse_ray_rotation():
    rng = np.random.default_rng(86)
    f = rng.normal(size=(22, 4))
    theta = 0.28
    report = quartets.convolution(theta, f)
    np.testing.assert_allclose(quartets.recurrence(theta, report, f), 0, atol=1e-12)
    rot = np.linalg.qr(rng.normal(size=(4, 4)))[0]
    result = quartets.fit(report @ rot, f @ rot, 1, 12)
    np.testing.assert_allclose(result["energy"], theta, atol=1e-7)
    assert result["held"]["relative"] < 1e-6


def test_4804():
    data = quartets.run()
    assert data["active_writes"] == [174, 177, 178, 181, 182, 185, 186, 189, 190, 193]
    assert len({r["active_sha256"] for r in data["receipts"].values()}) == 1
    assert max(data["checks"]["rotations"]) < 1e-11
    assert data["checks"]["residual"] < 1e-10
    for row in data["quartets"]:
        assert row["pulse_singular_values"][1] > 180
        assert row["pulse_singular_values"][2] < 1e-8
        assert row["early"]["held"]["relative"] < 0.0003
        assert min(np.ravel(row["symmetry"]["orbit_singular_values"])) > 0.0045
        sv = row["symmetry"]["commutator_singular_values"]
        assert sv[-1] < 1e-12 and sv[-2] > 0.87
        r = row["residual"]
        assert 68 < r["nominal"]["chi2"] < 69
        assert r["sibling"]["chi2"] > 140
        assert r["continuum"]["chi2"] > 2e5
        assert r["no_outgoing"]["outgoing_transverse"] > 9e3
        low, high = r["crossings_95"]
        assert r["sibling"]["energy"] < low < r["nominal"]["energy"] < high
