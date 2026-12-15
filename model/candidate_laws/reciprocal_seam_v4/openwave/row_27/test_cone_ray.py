"""Shoot the affine null geodesic in the independent station label y."""

import json
from math import asin, atan2, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from . import cone_ray as cr


def shoot(mu, bulge, sine):
    a, b = 0.375, 0.5
    energy, angular = sqrt(1 - a * a), a * sine
    f0 = energy**2 - 2 * mu / a

    def geometry(y):
        f, df = 1 - y * y - 2 * mu / y, -2 * y + 2 * mu / y**2
        factor = 4 * (y - a) * (b - y) / (b - a) ** 2
        r = y * (1 + bulge * mu * factor**3)
        dr = r / y + y * bulge * mu * 3 * factor**2 * 4 * (a + b - 2 * y) / (b - a) ** 2
        return f, df, r, dr

    def ray(_, state):
        y, dy, _, _ = state
        f, df, r, dr = geometry(y)
        dt, dp = f0 / (energy * f), angular / r**2
        ddy = (
            df * dy**2 / (2 * f)
            - f * energy**2 * df * dt**2 / (2 * f0)
            + f * r * dr * dp**2
        )
        return dy, ddy, dt, dp

    def arrived(_, state):
        return state[0] - b

    arrived.terminal = True
    sol = solve_ivp(
        ray,
        (0, 0.25),
        (a, sqrt(f0 * (1 - sine**2)), 0, 0),
        events=arrived,
        method="DOP853",
        rtol=3e-13,
        atol=2e-15,
        max_step=0.005,
    )
    assert sol.status == 1
    y, dy, time, angle = sol.y_events[0][0]
    return time, angle, atan2(angular / b, dy / sqrt(geometry(y)[0]))


def test_held_ray_and_control():
    receipt = json.loads(cr.OUT.read_text())
    for key, mu, bulge in (("blank", 0, 0), ("trial", 1e-4, 0), ("bulge", 1e-4, 5)):
        radial = shoot(mu, bulge, 0)[0]
        time, phi, beta = shoot(mu, bulge, 1 / 3)
        measured = cr.forecast(cr.example(mu, bulge))
        predicted = dict(
            radar=radial,
            landing=phi,
            incidence=beta,
            bend=phi + beta - asin(1 / 3),
            proper_excess=2 * cr.Q * (time - radial),
            chart_return=2 * time,
        )
        for k, value in predicted.items():
            np.testing.assert_allclose(
                [measured[k], receipt[key][k]], value, rtol=0, atol=1e-12
            )
        assert 2 * time < 0.324
    for k in ("radar", "incidence"):
        assert receipt["trial"][k] == receipt["bulge"][k]
    for k in ("bend", "proper_excess"):
        assert receipt["trial"][k] > receipt["blank"][k] > receipt["bulge"][k]


def test_mass_derivatives_and_local_gain():
    e = 1e-6
    plus, minus = (cr.forecast(cr.example(t)) for t in (e, -e))
    for k, value in cr.slopes().items():
        np.testing.assert_allclose(
            [
                json.loads(cr.OUT.read_text())["per_unit_mass"][k],
                (plus[k] - minus[k]) / (2 * e),
            ],
            value,
            rtol=0,
            atol=1e-9,
        )

    def changed(y):
        n, r, length = cr.example(e)(y)
        gain = 1 + 0.17 * cr.bump(y)
        return gain * n, gain * r, length

    for k, v in cr.forecast(changed).items():
        assert abs(plus[k] - v) < 1e-13


def test_full_profile_control():
    def control(y):
        e, b = cr.signals(y)
        return e - 10 * cr.bump(y), b

    eps = 1e-6
    plus, minus = (cr.forecast(cr.example(t, 5)) for t in (eps, -eps))
    for k, value in cr.slopes(control).items():
        assert value < 0 < cr.slopes()[k]
        assert abs((plus[k] - minus[k]) / (2 * eps) - value) < 1e-9
