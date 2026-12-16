"""Independent time convolutions and controls for both pulse tests."""

import json
from math import exp, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import j0

from . import k_pilot as k


def test_inputs_and_receipt():
    assert k.report() == json.loads(k.OUT.read_text())
    assert np.array_equal(k.records()[1], np.eye(3))
    for native in [False, True]:
        result = k.third(k.records(), native)
        assert result["pair_ten_ppm"] > 50
        # Separate proof that all delay distributions on 0..9 pass
        # through a strictly negative bound on their third difference.
        for d, upper in enumerate(result["upper_ppm"][:10]):
            assert upper < 33 * d * d - 1460
        assert 33 * 81 - 2 * 1460 == -247


def test_discrete_and_continuous_smoothing():
    # A point pair with separation 7 or 24 on the plane. Integrate the
    # spectrum to pi/2, well above this calibrated comparison band.
    for r in (0, 7, 24):
        u = np.array(
            [
                quad(
                    lambda x: j0(r * x),
                    0,
                    pi / 2,
                    weight="sin",
                    wvar=float(n),
                    epsabs=1e-13,
                )[0]
                for n in k.N
            ]
        )
        for j in (2, 3, 4, 5):
            t = 196 / j
            assert abs(k.heat_weights(t) @ u - exp(-r * r / (4 * t))) < 1e-11
    # For the native weights test single spectral lines, including zero.
    for theta in (0, 0.01, 0.2, 0.6, 1.2):
        u = k.N if theta == 0 else np.sin(k.N * theta) / np.sin(theta)
        for t in (39.2, 98):
            assert (
                abs(
                    k.heat_weights(t, True) @ u
                    - 2 * t * exp(-4 * t * np.sin(theta / 2) ** 2)
                )
                < 1e-10
            )


def test_odd_extension_and_shifted_filter():
    # Directly use a two-write signed pilot, without simultaneous diagonalization.
    q = k.records()
    double = np.concatenate([-q[:0:-1], q])
    w, err = k.pulse_weights()
    assert err < 2e-10
    x = k.CENTRES
    z = np.add.outer(x, x)
    gaussian = np.exp(-((z[:, :, None] - np.arange(-200, 201)) ** 2) / 144) / sqrt(
        144 * pi
    )
    for u in (np.eye(6)[0], np.arange(-3, 3), np.array([1, -2, 3, -1, 2, -3])):
        a = u.reshape(2, 3)
        signal = sum(
            a[i] @ double[10 + i - j : 411 + i - j] @ a[j]
            for i in range(2)
            for j in range(2)
        )
        np.testing.assert_allclose(signal, -signal[::-1], atol=1e-13)
        phi = gaussian @ signal
        h = 100 * phi * np.exp(-(np.subtract.outer(x, x) ** 2) / 144) / z
        v = k.V @ h @ k.V / (k.V @ k.V)
        assert abs(v - w @ signal[201:]) < 1e-13
        assert v < -487e-9 * (u @ u)
    # The raw smoothed samples at these delays are all positive.
    assert np.all(gaussian.reshape(-1, 401) @ double[10:411].reshape(401, 9) > 0)


def test_positive_ray_control():
    x = k.CENTRES
    s = np.add.outer(x, x)
    a = np.subtract.outer(x, x)
    for length in (7, 40, 96, 119):
        phi = (
            np.exp(-((s - length) ** 2) / 144) - np.exp(-((s + length) ** 2) / 144)
        ) / sqrt(pi * 144)
        G = 100 * phi * np.exp(-a * a / 144) / s
        assert np.linalg.eigvalsh(G)[0] > -1e-14
        assert k.V @ G @ k.V > 0
    # Positive spectral weights alone do not suffice. A single oscillator
    # swings through both signs in time, and can fail the same test.
    assert (
        min(
            k.pulse_weights()[0] @ np.sin(k.N * theta) / np.sin(theta)
            for theta in (0.1, 0.2, 0.3, 0.4, 0.5)
        )
        < -1e-4
    )
