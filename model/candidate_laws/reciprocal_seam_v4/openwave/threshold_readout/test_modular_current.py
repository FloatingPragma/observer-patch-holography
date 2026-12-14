"""Predict active signs from the earlier held experiment, then vary the question."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import modular_current as m


def receipt(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


DATA = receipt(m)
OLD = receipt(m.c)
V = m.cancelling(m.calibration(OLD, "positive")[2])
SCORE = np.array([1, -1, 1j, -1j]) / 2


def rates(key, gate="restored"):
    return np.array(DATA["measurements"][gate][key]) / DATA["unit"]


def test_replay():
    m.verify(m.read(), DATA)


def test_local_calibration_and_held_charge():
    # Use only the first line at active C, with site 7's answer discarded.
    q = rates("positive") @ SCORE
    z = m.calibration(OLD, "positive")[2][:, 1]
    k = q[0, 1].sum() / z[0].sum()
    assert abs(z[0].sum()) > 0.0026
    # Independent two-level source, with C,D wait phases in the old sign.
    h = np.pi / 4 * np.array([[1, -1], [-1, 1]]) + np.diag([0, 1 / 12])
    u = expm(-1j * h)
    assert abs(k - u[1, 0].conjugate() * u[1, 1] * np.exp(1j / 6)) < 1e-9
    for key in ("positive", "upper"):
        n, p, old_z = m.calibration(OLD, key)
        assert min(n) > 0.005 and min(p) > 0.009
        z = old_z[:, 1]
        inputs = np.vstack([z, V @ z])
        assert np.linalg.svd(z, compute_uv=False).min() > 0.001
        assert np.max(abs(inputs)) < 0.017
        y = rates(key) @ SCORE
        assert abs(y.sum(axis=1)).max() < 1.1e-12
        assert np.max(abs(y[:, 1] - k * inputs)) < 1e-11
        assert np.max(abs(rates(key, "held") @ SCORE)) < 2e-12
        assert abs(y[2, 1].sum()) < 1.1e-12
        assert abs((rates(key, "changed") @ SCORE)[2, 1].sum()) > 0.00046
        # Marking the initial charge erases the signal. The ± and ±i
        # mixtures agree before any question about the held charge.
        a, b, c, d = rates(key).T
        assert np.max(abs((a + b) - (c + d))) < 3e-12


def test_modular_projection_and_entropy_derivatives():
    got = []
    for name, targets in (
        ("positive", [-1.001514 + 0.020013j, -0.525913 - 0.022664j]),
        ("upper", [-0.627711 - 0.006566j, -0.615583 - 0.001685j]),
    ):
        n, p, _ = m.calibration(OLD, name)
        k = np.log(n / p)
        out = rates(name)
        y = (out @ SCORE)[:, 1]
        z = y.sum(axis=1)
        assert min(abs(z[:2])) > 0.0013 and np.max(abs(y).sum(axis=1)) < 0.0093
        assert np.max(abs(k)) < 0.97
        response = y @ k
        gain = response[:2] / z[:2]
        np.testing.assert_allclose(gain, targets, rtol=0, atol=1e-6)
        got.append(z)
        assert abs(np.log(n.sum() / p.sum()) + 0.621215965) < 1e-8
        if name == "positive":
            assert abs(response[2]) > 0.000618
        else:
            assert abs(response[2]) < 0.000018
        # Actual terminal distributions. Include one more outcome for misses.
        a = out.reshape(3, 4, 4)
        a = np.concatenate((a, 1 - a.sum(1, keepdims=True)), axis=1)
        ref = np.r_[n / 2, p / 2, 1 - (n + p).sum() / 2]
        assert a.min() > 0 and ref.min() > 0

        def entropy(t):
            dist = ref[None, :, None] * (1 - t) + t * a
            return -(dist * np.log(dist)).sum(1)

        h = 1e-5
        direct = (-3 * entropy(0) + 4 * entropy(h) - entropy(2 * h)) @ SCORE / (2 * h)
        np.testing.assert_allclose(direct, response, atol=1e-9, rtol=0)
    np.testing.assert_allclose(*got, atol=2e-12, rtol=0)
