"""Synthetic static balls. Compare nested spatial surveys with null flights.

No pressure law or v4 flight is assumed. Two stationary stations exchange
pulses on the same outward ray. Hold the launch bearing fixed and reverse
the ray immediately for the echo. Neither clock needs an agreed origin.
"""

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss

INNER, OUTER, B = 1.5, 2.5, 0.75


def profile(x, m, c, varying):
    # Log radial gain G and log lapse phi per unit perturbation. Match
    # values and first derivatives to a regular core below the ray.
    gain = np.where(x < 1, (5 * x**2 - 3 * x**4) / 2, 1 / x)
    lapse = np.where(x < 1, (x**2 - 3) / 2, -1 / x)
    return m * gain + varying * 0.05 * x**2, c * lapse + varying * 0.08 * x**2


def survey(x, arm):
    """Reconstruct A and C from the ball means without profile derivatives."""
    _, rim = profile(x, *arm)
    nodes, weights = leggauss(16)
    a = c = 0.0
    for lo, hi in [(0, 1), (1, x)]:
        r = (hi + lo + (hi - lo) * nodes) / 2
        gain, lapse = profile(r, *arm)
        measure = weights * r**2 * (hi - lo) / 2
        a += measure @ gain
        c += 3 * (measure @ (rim - lapse))
    return a, c


def predict(arm):
    # Integrate K dC or K d(A+C) by parts over surveyed radii.
    nodes, weights = leggauss(20)
    x = np.r_[INNER, (INNER + OUTER + (OUTER - INNER) * nodes) / 2, OUTER]
    a, c = np.array([survey(r, arm) for r in x]).T
    d = np.sqrt(x**2 - B**2)

    def parts(values, kernel, minus_log_derivative):
        y = values * kernel
        interior = (y * minus_log_derivative)[1:-1]
        return y[-1] - y[0] + (OUTER - INNER) / 2 * (weights @ interior)

    clock = parts(c, x**-3, 3 / x)
    bend = parts(a + c, B / (x**3 * d), 3 / x + x / d**2)
    # In the echo derivative the lapse contrast phi(x)-phi(INNER)
    # multiplies -d(x²/d)/dx. Its outer endpoint gives the last term.
    echo = parts(a + c, 1 / (x * d), 1 / x + x / d**2) - OUTER**2 / d[-1] * clock
    return np.array([clock, bend, echo])


def flight(t, arm):
    # Static metric -N² dt² + g² dx² + x² dΩ². Unit locally emitted
    # energy gives conserved E=N_inner and angular momentum B.
    nodes, weights = leggauss(32)
    x = (INNER + OUTER + (OUTER - INNER) * nodes) / 2
    dx = weights * (OUTER - INNER) / 2
    g, lapse = np.exp(t * np.array(profile(x, *arm)))
    energy, receiver = np.exp(t * profile(np.array([INNER, OUTER]), *arm)[1])
    radial = np.sqrt((energy / lapse) ** 2 - (B / x) ** 2)
    travel = dx @ (g * energy / (lapse**2 * radial))
    swept = dx @ (g * B / (x**2 * radial))
    bearing = np.arcsin(B * receiver / (OUTER * energy)) - np.arcsin(B / INNER)
    arrivals = receiver * (travel + np.array([0, 1]) / energy)
    return np.array(
        [np.log(arrivals[1] - arrivals[0]), swept + bearing, energy * travel]
    )


@pytest.mark.parametrize(
    "arm", [(4, 4, False), (4, 0, False), (0, 4, False), (2, 1, True)]
)
def test_clock_bend_and_half_echo(arm):
    flat = np.sqrt(OUTER**2 - B**2) - np.sqrt(INNER**2 - B**2)
    np.testing.assert_allclose(flight(0, arm), [0, 0, flat], rtol=0, atol=1e-14)
    step = 0.0005
    runs = np.array([flight(i * step, arm) for i in (-2, -1, 1, 2)])
    slopes = np.array([1, -8, 8, -1]) @ runs / (12 * step)
    np.testing.assert_allclose(slopes, predict(arm), rtol=0, atol=1e-10)
