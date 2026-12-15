"""Verify the continuous branch and test the competing price assignments."""

import json

import numpy as np

from . import action_ramp as r


def test_continuous_lift():
    source, _, _, x, _ = r.a.edge.apparatus()
    assert r.certify(source, x) == 35


def test_returns_and_both_prices():
    saved = json.loads(r.OUT.read_text())
    data = r.read()
    s, f, mirror, x, _ = r.a.edge.apparatus()
    assert (
        saved["manifest_sha256"]
        == data["manifest_sha256"]
        == r.a.edge.p.c.waves.step.PIN
    )
    assert saved["holders"] == list(r.a.edge.p.PATH)
    assert saved["lifted_indices"] == data["lifted_indices"] == [0, 1, 2]
    assert 1.4e-7 < data["cut_margin_at_centre"] < 1.6e-7
    phases, u = r.a.edge.spectrum(f)
    parity = np.diag(u.conj().T @ u[mirror])
    np.testing.assert_allclose(parity[3:6], [1, 1, -1], rtol=0, atol=1e-10)
    lift = phases.copy()
    lift[:3] += 2 * np.pi
    diag = np.diag(u.conj().T @ sum(s._generator(k) for k in s.layers) @ u).real
    assert np.argmin(lift) == np.argmax(diag) == 3
    assert np.argmin(diag) == 1
    for v, old in zip(data["minima"], saved["minima"], strict=True):
        for key, value in v.items():
            assert abs(value - old[key]) < 1e-9
        i = v["index"]
        p = v["nonzero_central_cut"]
        assert abs(1 - (1 + (np.cos(0.5) - 1) * p) ** 2 - v["moved"]) < 1e-12
        for sign in (-1, 1):
            weights = abs(u.conj().T @ (np.exp(sign * 0.5j * x[0]) * u[:, i])) ** 2
            assert abs(weights @ diag - diag[i] - v["price_change"]) < 1e-10
            assert abs(weights @ lift - lift[i] - v["phase_change"]) < 1e-10
    assert saved["minima"][0]["phase_change"] > 0.27
    assert saved["minima"][0]["price_change"] < -0.047
    for row, old in zip(data["comparisons"], saved["comparisons"], strict=True):
        j = row["target"]
        dist = np.abs(
            np.angle(np.exp(1j * (phases[None, :] - phases[:, None] - row["centre"])))
        )
        assert dist[3, j] < 5e-9
        dist[3, j] = np.inf
        assert dist.min() > 0.0004
        p = row["predicted_power"]
        assert p > 7e-12
        assert abs(p - old["predicted_power"]) < 1e-14
        assert abs(row["gap"] - old["gap"]) < 1e-10
        for z in (row, old):
            assert abs(np.linalg.norm(z["return_mean"]) / p - 1) < 2e-6
