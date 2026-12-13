"""Check neutral calibration, positivity, relative phases and the many-body limit."""

from pathlib import Path
import json

import numpy as np

from ...runner import check
from . import response


def test_meter():
    table = response.read()
    check(table, json.loads(Path(response.__file__).with_suffix(".json").read_bytes()))
    for r in table["trials"]:
        q = np.array(r["real"]) + 1j * np.array(r["imag"])
        theta = np.array([0, *r["lines"]])
        p = 2 * (1 - np.cos(theta) + np.sin(theta))
        np.testing.assert_allclose(
            np.linalg.eigvalsh(q), np.sort(p), atol=1e-13, rtol=0
        )
        z = np.array([1, 2 + 3j, -1j]) / np.sqrt(15)
        assert abs(response.meter(z, q) - np.vdot(z, q @ z)) < 1e-13
        assert abs(r["min_eigenvalue"]) < 1e-13
        assert all(0 < t < np.pi for t in r["lines"])
    r = table["trials"][1]["runs"]
    assert r["minus"][0][1] - r["plus"][0][1] > 0.09
    assert r["minus"][1][2] - r["plus"][1][2] > 0.11


def test_neutral_and_phase_blindness():
    x, y, z = np.eye(3)
    a, b = [np.outer(d, d) for d in (x - y, y - z)]
    t = np.eye(3) - (1 + 1j) * a / 2
    q, _ = response.operator((0, 0))
    np.testing.assert_allclose(q, 1.5 * a + b + t.conj().T @ b @ t, atol=1e-13, rtol=0)
    # A common phase for the observer and reference cancels.
    g, h = response.screen.ops(
        np.array([0, 1]), response.RATE, 1 / response.PHASE_DENOMINATOR
    )
    for dt in (0, 1.1, 4.8):
        u = np.exp(-1j * dt) * h @ g
        ref = response.screen.modes(h @ g)[0][0] * np.exp(-1j * dt)
        alt, angles = response.relative(u)
        np.testing.assert_allclose(
            alt, response.operator((0, 1))[0], atol=1e-13, rtol=0
        )
        np.testing.assert_allclose(
            angles, response.operator((0, 1))[1], atol=1e-13, rtol=0
        )
        w = u / ref
        np.testing.assert_allclose(
            response.operator((0, 1))[0],
            2 * np.eye(3) - (1 - 1j) * w - (1 + 1j) * w.conj().T,
            atol=1e-13,
            rtol=0,
        )


def test_two_independent_lines():
    # Two identical independent antisymmetric modes on isolated links.
    def f(theta):
        return 2 * (1 - np.cos(theta) + np.sin(theta))

    assert abs(2 * f(np.pi / 2) - 8) < 1e-13 and abs(f(np.pi) - 4) < 1e-13


def test_connected():
    data = response.additive()
    assert data["forbidden_amplitude"] == 0
    assert np.linalg.norm(data["commutator"]) > 0.6
    assert data["sharp_change"] > 0.27
    assert data["independent_sum"] - data["combined"] > 3
    assert np.ptp(data["complementary_readings"]) < 1e-11
    assert data["complementary_lines"][1] > 2
