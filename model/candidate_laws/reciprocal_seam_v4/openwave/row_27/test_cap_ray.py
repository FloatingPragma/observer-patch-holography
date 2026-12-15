"""Integrate outgoing null rays in affine time, without a turning-point quadrature."""

import json
from math import atan2, log, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad, solve_ivp

from . import cap_ray as c


def factor(x, lam, x0):
    """Lapse perturbation and x derivative. Zero outside the first annulus."""
    if x <= x0 or x >= 1:
        return 0.0, 0.0
    v = (2 * x - 1 - x0) / (1 - x0)
    w = 1 - v**2
    return (
        (x**2 - lam) * v * w**3,
        2 * x * v * w**3 + (x**2 - lam) * 2 * w**2 * (1 - 7 * v**2) / (1 - x0),
    )


def trial(a, m, b, length, mu, t, slip=False):
    lam, z = (a / length) ** 2, t * mu / a

    def metric(r):
        x = a / r
        f, dx = factor(x, lam, a / m) if slip else (0, 0)
        return 1 - (r / length) ** 2 - 2 * t * mu / r, 1 + z * f, z * dx

    def lapse(r):
        f, s, _ = metric(r)
        return s * sqrt(f)

    # Initial unit frequency in the emitter frame and angular momentum a.
    energy = lapse(a)

    def path(_, rvp):
        r, v, _ = rvp
        x = a / r
        _, s, ds = metric(r)
        acc = x / r * (energy**2 * ds / s**3 + x * (1 - 3 * z * x))
        return v, acc, a / r**2

    def at_receiver(_, rvp):
        return rvp[0] - b

    at_receiver.terminal = True
    sol = solve_ivp(
        path,
        (0, 4 * b),
        (a, 0.0, 0.0),
        method="DOP853",
        events=at_receiver,
        rtol=2e-13,
        atol=1e-14,
        max_step=a / 20,
    )
    assert sol.status == 1
    r, v, phi = sol.y[:, -1]
    f, s, _ = metric(r)
    assert v > 0
    assert abs(v**2 + f * (a / r) ** 2 - (energy / s) ** 2) < 1e-11
    beta = atan2(a / r, v / sqrt(f))
    return np.array([phi, log(lapse(b) / energy), beta, phi + beta - pi / 2])


def derivative(a, m, b, length, mu, slip=False):
    def central(h):
        u, v = (trial(a, m, b, length, mu, t, slip) for t in (h, -h))
        return (u - v) / (2 * h)

    return (4 * central(0.002) - central(0.004)) / 3


def test_forecast_and_scales():
    assert json.loads(c.OUT.read_text()) == json.loads(json.dumps(c.receipt()))
    y = c.A / c.B
    for lam in (0, 0.0625, *c.blind(y), 0.248):
        length = c.A / sqrt(lam) if lam else np.inf
        args = (c.A, c.M, c.B, length, c.MU)
        base, slopes = c.reading(y, lam)
        np.testing.assert_allclose(trial(*args, 0), base, atol=1e-12, rtol=0)
        np.testing.assert_allclose(
            derivative(*args), np.array(slopes) * c.MU / c.A, atol=4e-8, rtol=0
        )
    assert c.reading(y, 0)[1][-1] == pytest.approx(2 * sqrt(1 - y**2))
    q, b = c.blind(y)
    assert q == pytest.approx(1 / 7)
    assert abs(c.reading(y, q)[1][1]) < 1e-13
    assert abs(c.reading(y, b)[1][3]) < 1e-13
    assert c.reading(y, b)[1][1] < 0
    assert c.reading(y, 0.248)[1][3] < 0


def test_nominal_error():
    args = (c.A, c.M, c.B, c.L, c.MU)
    y, lam, k = c.A / c.B, (c.A / c.L) ** 2, c.MU / c.A
    for h in (c.DIAL, 0.1):
        arms = trial(*args, h) - trial(*args, -h)
        error = abs(arms / (2 * h) - k * np.array(c.reading(y, lam)[1]))
        assert np.all(error < c.bounds(y, lam, k, h, 0))
    with pytest.raises(ValueError):
        c.bounds(y, lam, k, 10, 0)
    with pytest.raises(ValueError):
        c.reading(y, y**2)


def test_same_clocks_and_radial_timing_can_change_bending():
    args = (c.A, c.M, c.B, c.L, c.MU)
    x0, lam = c.A / c.M, (c.A / c.L) ** 2
    for r in (c.A, c.M, c.B):
        assert factor(c.A / r, lam, x0) == (0, 0)

    # Extra first derivative of the radial time integral in area radius.
    def extra(r):
        return -factor(c.A / r, lam, x0)[0] / (1 - (r / c.L) ** 2)

    assert abs(quad(extra, c.A, c.M)[0]) < 1e-14
    assert abs(quad(extra, c.M, c.B)[0]) < 1e-14
    d, floor = c.slip(x0, lam)
    assert d > floor > 0.017
    diff = derivative(*args, slip=True) - derivative(*args)
    np.testing.assert_allclose(
        diff, c.MU / c.A * np.array([d, 0, 0, d]), atol=4e-9, rtol=0
    )
