"""Independent algebra, finite differences and the measured alternatives."""

import json
from math import sqrt

import numpy as np
from scipy.integrate import quad

from . import envelope as e
from .experiment import replay, rounded


def test_null_envelope():
    for t in np.linspace(-0.38, 0.38, 21):
        a, b, c = e.family(t)
        m = np.array([a, b, c])
        np.testing.assert_allclose(
            m @ e.ETA @ m.T, np.diag([1, 0, c @ e.ETA @ c]), atol=2e-14
        )
        h = 1e-5
        np.testing.assert_allclose(
            (np.array(e.family(t + h)[:2]) - np.array(e.family(t - h)[:2])) / (2 * h),
            m[1:],
            atol=4e-10,
        )
    for z in [-0.75, 0, 0.75]:
        x = np.array([0.0, 0, 0, z])
        for alpha in [-0.15, 0, 0.35]:
            g, b, k, d, t = e.survey(x, alpha)
            assert abs(t) < 2e-13 and abs(d - sqrt(1 - z * z)) < 1e-13
            c = sqrt(1 + alpha**2)
            assert abs(k - c + alpha * z) < 1e-13
            assert abs(b @ np.linalg.solve(g, b)) < 1e-13
            np.testing.assert_allclose(b, [1, 0.6, 0.8, 0], atol=2e-13)
            length = quad(
                lambda w, c=c, alpha=alpha: 1 / (sqrt(1 - w * w) * (c - alpha * w)),
                0,
                z,
            )[0]
            assert abs(c * d / k - np.cos(length) - alpha * np.sin(length)) < 1e-12


def test_direct_einstein_tensor():
    trials, controls = e.geometry()
    assert np.max(trials[:, 3]) < 4e-6
    assert min(abs(controls[:, 1])) > 0.35
    assert abs(controls[0, 0]) < 1e-12 and controls[1, 0] > 0.1


def test_transverse_price():
    obj = rounded(e.transverse())
    replay(obj, json.loads((e.HERE / "transverse.json").read_text()))
    assert obj["rate"][0] < sqrt(7) / 4 < obj["rate"][2]
    m = (41 / 35) ** 2
    s = sqrt(7) / 4
    assert obj["spatial"][0] < m * s < obj["spatial"][2]
    assert obj["linear_prediction"][0] < m * s < obj["linear_prediction"][2]
    assert obj["radiation_prediction"][0] < m / s < obj["radiation_prediction"][2]
    assert obj["radiation_prediction"][0] > obj["spatial"][2] * 2
