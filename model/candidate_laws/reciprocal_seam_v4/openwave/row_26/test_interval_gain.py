"""Two normalized pulse windows. All metric and field controls are conditional."""

from math import atanh, exp, pi, sqrt

import numpy as np


R = np.array([1 / 4, 1 / 2])
Q = np.sqrt(1 - R**2)
Y, W = np.polynomial.legendre.leggauss(48)
W *= np.exp(1 - 1 / (1 - Y**2))
W /= W.sum()
Y *= 0.05
Z = 1 + Y[None, :] - Y[:, None]
K = float(W @ (1 / Z**2) @ W) / (4 * pi**2)


def blank(at, start, dt):
    # Full two-point kernel on the stationary ray, no short-lag approximation.
    scale = 0.5 * exp(start) / sqrt(1 - at**2)
    a = scale * np.exp(dt * Y[:, None])
    b = scale * np.exp(dt * (1 + Y[None, :]))
    sep = (at * b - at * a) ** 2 - (a - b) ** 2
    return -W @ (a * b / (4 * pi**2 * sep)) @ W


def read(c0, c1):
    # Only the four covariance readings enter the transfer comparison.
    local = -0.5 * np.log(c1 / c0)
    return local, local[1] - local[0]


def test_blank_transfer_without_a_lapse_in_the_reader():
    for width in (0.005, 0.0025):
        dt = width / Q[0]
        launch = -0.195
        arrival = launch + atanh(R[1]) - atanh(R[0])
        assert launch - 0.05 * dt > -0.20 and arrival + 1.05 * dt < 0.13
        values = np.array(
            [blank(r, t, dt) for r, t in zip(R, [launch, arrival], strict=True)]
        )
        assert abs(sqrt(values[0] / values[1]) - sqrt(0.8)) < 1e-11
        correction = values * (Q * dt) ** 2 / K
        assert np.all(
            (1 - correction > 0) & (1 - correction < 2.70e-6 * (width / 0.005) ** 2)
        )


def test_station_gains_and_smooth_terms():
    gains = np.array([0.9, 1.2])
    mu = 0.001
    lapses = np.sqrt(Q**2 - 2 * mu / R)
    ratio = lapses / Q
    # Change even the emitter spacing. The common time factor must drop out.
    d0 = 0.005 * Q / Q[0]
    d1 = 1.03 * ratio * d0
    c0 = gains**2 * K / d0**2
    c1 = gains**2 * K / d1**2
    loc, result = read(c0, c1)
    np.testing.assert_allclose(loc, np.log(d1 / d0), rtol=0, atol=1e-14)
    assert abs(result - np.log(ratio[1] / ratio[0])) < 1e-14 and result > 0.0016
    # A smooth constant covariance changes the finite reading, vanishing quadratically.
    err = []
    for n in (1, 2, 4):
        _, value = read(c0 * n * n, c1 * n * n - gains**2 * np.array([0.01, 0.03]))
        err.append(abs(value - result))
    assert 0 < err[0] < 0.00003 and np.all(
        np.array(err[1:]) < 0.251 * np.array(err[:-1])
    )
    # A varying gain can hide *both* local duration changes.
    hidden = read(c0, c1 * (d1 / d0) ** 2)
    assert np.max(abs(hidden[0])) < 1e-14
