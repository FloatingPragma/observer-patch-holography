"""Check the hidden-order reduction and a forecast from three independent rates."""

import json
from pathlib import Path

import numpy as np

from . import pair_vertex_return as c

DATA = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
EYE = np.eye(66)


def test_ports():
    c.verify(c.read(), DATA)
    obs = np.array(DATA["registered"]) / c.UNIT
    marked = obs[:, 5:10]
    blocked = np.array(DATA["blocked"]) / c.UNIT
    assert (np.ptp(marked, axis=0) == 0).all()
    assert (np.ptp(blocked, axis=0) == 0).all()
    assert np.max(obs[:, 10]) < 0.00050
    assert obs[2, 4] > 0.01118 and obs[3, 4] < 0.00089
    assert obs[0, 4] > 0.00672 and obs[1, 4] < 0.00586
    assert obs[2, 3] > 0.00151 and obs[3, 3] < 0.00025


def test_forecast():
    calibration = json.loads(Path(c.p.__file__).with_suffix(".json").read_bytes())
    g, tau = c.p.estimate(calibration["registered"]["local"])
    a, b, u, f = c.sweep(calibration=(g, tau))
    np.testing.assert_allclose(u, np.block([[a, b], [b, a]]), rtol=0, atol=1e-12)
    s = np.linalg.svd(b, compute_uv=False)
    assert np.max(abs(s[:11] - np.sqrt(0.5))) < 1e-10 and max(s[11:]) < 1e-11
    power = np.linalg.matrix_power(a, c.M)
    assert np.linalg.norm(power, 2) < 0.00038
    # Score all five output modes, retaining the finite feed correction.
    for omega, row in zip(DATA["frequencies"], DATA["registered"], strict=True):
        z = np.exp(1j * omega)
        r = np.linalg.inv(EYE - z * a)
        transfer = a + z * b @ r @ b
        expected = transfer - z * b @ r @ (EYE - z**c.M * power) @ r @ b / c.M
        predicted = abs(f.conj().T @ expected @ f[:, 0]) ** 2
        np.testing.assert_allclose(
            predicted, np.array(row[:5]) / c.UNIT, rtol=0, atol=1e-8
        )
        np.testing.assert_allclose(
            transfer.conj().T @ transfer, EYE, rtol=0, atol=2e-12
        )
        bound = (
            1.00038
            * np.linalg.norm(f[:, -1].conj() @ b @ r)
            * np.linalg.norm(r @ b @ f[:, 0])
            / c.M
        )
        amplitude = abs(f[:, -1].conj() @ transfer @ f[:, 0])
        assert bound * (2 * amplitude + bound) < 0.00008
        assert abs(amplitude**2 - predicted[-1]) < 0.00008
        # Delay matrix directly by differentiation, and as hidden probability.
        delay = transfer.conj().T @ (z * b @ r @ r @ b)
        np.testing.assert_allclose(
            delay, (r @ b).conj().T @ (r @ b), atol=1e-11, rtol=0
        )
    assert 1e-10 * 3 * (11 * 3.3 + 6 * 1.1) * c.M < 0.000027


def test_pair_crossings():
    a, b, u, _ = c.sweep()
    q = np.sort(-np.angle(np.linalg.eigvals(u)) % (2 * np.pi))
    assert np.max(abs(q[:2] - np.array(c.FREQ[:2]))) < 1e-8
    for sign, angle in zip((1, -1), q[:2], strict=True):
        w, x = np.linalg.eig(a + sign * b)
        z = np.exp(1j * angle)
        j = np.argmin(abs(z * w - 1))
        assert abs(z * w[j] - 1) < 1e-12
        v = x[:, j]
        hidden = z * np.linalg.solve(EYE - z * a, b @ v)
        assert np.linalg.norm(hidden - sign * v) < 1e-11
        assert np.linalg.norm(z * (a @ v + b @ hidden) - v) < 1e-11
