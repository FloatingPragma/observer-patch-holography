"""Shoot affine null rays at fixed receiving homes and at fixed launch angles."""

from math import asin, atan2, atanh, cos, log, sin, sqrt, tan

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

U, V = 0.25, 0.5
ANGLES = (asin(1 / 3), asin(1 / 2))


def ray(alpha, mass, drift=0):
    """Unit launch frequency, e = F dt/dλ. Recover incidence from the tangent."""

    def f(r):
        return 1 - (1 + drift) * r**2 - 2 * mass / r

    e, ell = sqrt(f(U)), U * sin(alpha)

    def ode(_, state):
        r, speed, _, _ = state
        return speed, ell**2 * (r - 3 * mass) / r**4, ell / r**2, e / f(r)

    def land(_, state):
        return state[0] - V

    land.terminal = True
    flight = solve_ivp(
        ode,
        (0, 0.5),
        [U, e * cos(alpha), 0, 0],
        events=land,
        method="DOP853",
        rtol=2e-13,
        atol=2e-15,
    )
    assert flight.status == 1
    r, speed, phi, duration = flight.y[:, -1]
    assert speed > 0
    beta = atan2(sqrt(f(r)) * ell / r, speed)
    # The second send has the same corrected proper-time spacing on Inner.
    gap = 0.005 * sqrt(1 - U**2)
    arrivals = [sqrt(f(V)) * (-0.195 + j * gap / e + duration) for j in (0, 1)]
    assert arrivals[1] / sqrt(f(V)) < 0.13
    return phi, beta, duration, (arrivals[1] - arrivals[0]) / gap


def trial(mass, fixed, drift=0):
    shots = []
    for alpha in ANGLES:
        if fixed:
            target = ray(alpha, 0)[0]
            alpha = brentq(
                lambda a: ray(a, mass, drift)[0] - target,
                alpha - 0.01,
                alpha + 0.01,
                xtol=2e-14,
            )
        phi, beta, _, z = ray(alpha, mass, drift)
        shots.append((alpha, phi, beta))
    k = sin(shots[1][2]) / sin(shots[1][0])
    assert sin(shots[0][2]) / sin(shots[0][0]) == pytest.approx(k, abs=1e-12)
    assert k == pytest.approx(U * z / V, abs=1e-12)
    b1, b2 = (
        log(tan(phi / 2)) + atanh(cos(a) / sqrt(1 - k**2 * sin(a) ** 2))
        for a, phi, _ in shots
    )
    return np.array([b2 - b1, log(z), *shots[0], *shots[1]])


@pytest.mark.parametrize("fixed", (True, False))
def test_two_aims(fixed):
    for a, duration in zip(ANGLES, (0.30166597845, 0.31257777127), strict=True):
        assert ray(a, 0)[2] == pytest.approx(duration, abs=2e-11)
    step = 1e-5
    slope = (trial(step, fixed) - trial(-step, fixed)) / (2 * step)
    np.testing.assert_allclose(slope[:2], [0.07041091067, 1.6], rtol=0, atol=5e-8)
    if fixed:
        np.testing.assert_allclose(slope[[3, 6]], 0, atol=1e-8)
        np.testing.assert_allclose(
            slope[[2, 4, 5, 7]],
            [-1.428171195, -0.367765168, -2.158580790, -0.490667856],
            atol=5e-8,
            rtol=0,
        )
    else:
        np.testing.assert_allclose(slope[[2, 5]], 0, atol=1e-8)
        np.testing.assert_allclose(
            slope[[3, 4, 6, 7]],
            [0.7661507895, 0.24120907566, 1.21863724093, 0.36706517419],
            atol=5e-8,
            rtol=0,
        )
    # A change of constant background curvature alters the clocks alone
    # among these two comparisons, even when the aim is adjusted.
    blank, other = trial(0, fixed), trial(0, fixed, drift=-1e-3)
    assert abs(blank[0]) < 2e-12 and abs(other[0]) < 2e-12
    assert other[1] - blank[1] > 1e-4
    changed = trial(1e-4, fixed)
    assert changed[0] == pytest.approx(
        (7.04097 if fixed else 7.04731) * 1e-6, abs=1e-11
    )
