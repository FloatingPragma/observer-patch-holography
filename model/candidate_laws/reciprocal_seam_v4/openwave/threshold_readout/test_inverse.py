"""Independent contact amplitudes, scale projection and readout error budgets."""

import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import inverse

RECORD = json.loads(Path(inverse.__file__).with_suffix(".json").read_bytes())
Q = np.array(
    [[0.5, 1 / sqrt(2), 0.5], [1 / sqrt(2), 0, -1 / sqrt(2)], [0.5, -1 / sqrt(2), 0.5]]
)
G = pi / 4


def pair_run(u, kind, launch=None):
    """Explicit diagonal prices, including inactive positions, and two-site rotations."""
    z = np.ones(4, complex) / 2 if launch is None else launch.copy()
    result = np.empty((12, 3, 2, 2))
    fields = np.array([[-2 if i <= j else 2 for j in range(3)] for i in range(4)]) + u
    for n in range(12):
        strength = {"registered": 0, "short": 1, "switch": 2 * (n % 2)}[kind]
        h = (fields**2).sum(axis=1) / 108 + strength * (fields @ Q[:, 2]) ** 2 / 432
        for layer in [[1], [0, 2]]:
            dst = z * np.exp(-1j * h)
            for j in layer:
                a, b = z[j : j + 2]
                d = (h[j + 1] - h[j]) / 2
                w = np.hypot(d, G)
                stay = cos(w) + 1j * d * sin(w) / w
                cross = 1j * G * sin(w) / w
                phase = np.exp(-1j * (h[j] + d + G))
                c, e = phase * np.array(
                    [stay * a + cross * b, cross * a + stay.conjugate() * b]
                )
                dst[j : j + 2] = [c, e]
                result[n, j] = [
                    [abs(b) ** 2, abs(a - b) ** 2 / 2],
                    [abs(e) ** 2, abs(c - e) ** 2 / 2],
                ]
            z = dst
    return result


@pytest.mark.parametrize("kind", ["registered", "short", "switch"])
def test_direct(kind):
    for u in [
        *np.eye(3, dtype=int),
        *-np.eye(3, dtype=int),
        np.array(RECORD["held_u"]),
    ]:
        a = pair_run(u, kind)
        b = inverse.bank(u, Q, kind)
        np.testing.assert_allclose(a, b, rtol=0, atol=2e-13)
    np.testing.assert_allclose(RECORD[kind]["held"], a, rtol=0, atol=2e-13)


def test_receipt_and_precision():
    check(inverse.read(False), RECORD)

    # Ratio with errors <=2 eps in each filtered difference.
    def error(eps, minimum):
        return (2 * G + 0.12) * 2 * eps / (minimum - 2 * eps)

    assert error(1e-5, 0.0117) < 0.003
    assert (108 / 8) * 3 * error(1e-8, 0.00025) < 0.006
    for tag in ("registered", "short", "switch"):
        assert min(RECORD[tag]["move_min"]) > 0.00025
    a = RECORD["registered"]["move_middle"]
    amp = abs(np.array(a["real"]) + 1j * np.array(a["imag"]))
    assert 38 < amp[0] / amp[1] < 39


def test_not_a_launch_or_spectral_fit():
    # A different, nonstationary launch. Every occupied contact still gives
    # the same signed relation without any assumption on incoming amplitudes.
    u = np.array([1, 1, -1])
    z = np.array([1 + 2j, -3j, -1, 2 - 1j])
    data = pair_run(u, "registered", z / np.linalg.norm(z))
    delta = data[:, :, 1] - data[:, :, 0]
    assert abs(delta[:, :, 0]).min() > 0.0001
    np.testing.assert_allclose(
        2 * G * delta[:, :, 1] + delta[:, :, 0] * (8 * u / 108), 0, atol=1e-14
    )
    marked = np.mean(
        [pair_run(u, "registered", x) for x in np.eye(4, dtype=complex)], axis=0
    )
    np.testing.assert_allclose(marked, 0.25, rtol=0, atol=1e-13)
