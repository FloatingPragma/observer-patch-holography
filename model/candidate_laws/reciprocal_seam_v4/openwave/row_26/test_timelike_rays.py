"""Direct Cartesian geodesics, independent of the radial change of variables."""

from math import atan2, pi, sqrt, tau

import numpy as np
import pytest
from scipy.integrate import solve_ivp


def cartesian(lam, q, b):
    """First outward crossing of the same rim after an inward launch.

    For ds²=N²(−dt²+dx²+dy²), choose units with energy H=√(p²+q N²)=1.
    Thus the Hamilton equations in rim time are x'=p and p'=−q N grad N.
    They stay regular through a radial turning point.
    """

    def equations(_, state):
        x, y, px, py = state
        r2 = x * x + y * y
        lapse = 1 + lam * r2 * (1 - r2)
        force = -2 * q * lapse * lam * (1 - 2 * r2)
        return px, py, force * x, force * y

    def rim(_, state):
        x, y = state[:2]
        return x * x + y * y - 1

    rim.direction = 1
    rim.terminal = True
    u = sqrt(1 - q)
    inward = sqrt((1 - b) * (1 + b))
    path = solve_ivp(
        equations,
        (0, 8),
        (1, 0, -u * inward, u * b),
        method="DOP853",
        rtol=2e-12,
        atol=2e-14,
        events=rim,
        first_step=0.25 * inward,
    )
    # Take a short first step for nearly grazing rays. A step beyond
    # re-entry can misidentify the initial point as an outward crossing.
    assert path.status == 1 and path.t[-1] > 0
    x, y, px, py = path.y[:, -1]
    assert x * px + y * py > 0
    assert abs(px * px + py * py - u * u) < 2e-11
    assert abs(x * py - y * px - u * b) < 2e-11
    # Positive angular momentum allows the hit to pass the antipode.
    # Here r N' ≤ .1, N ≤ 1.1, hence d log(r f)/d log r ≥ 1−.11/.79.
    # The sweep is ≤ 2 acos(b)/.86 < 2π, so no winding is lost.
    return path.t[-1], atan2(y, x) % tau


def integrate(lam, q, n):
    # Use launch angle to smooth the grazing end. Weights are for db.
    nodes, weights = np.polynomial.legendre.leggauss(n)
    angles = (nodes + 1) * pi / 4
    b = np.sin(angles)
    db = weights * np.cos(angles) * pi / 4
    t, phi = np.array([cartesian(lam, q, v) for v in b]).T
    return (db @ (2 * b * t), db @ (3 * b**2 * phi))


@pytest.mark.parametrize("lam", [0, 0.4])
@pytest.mark.parametrize("q", [0, 0.5])
def test_chords_and_averages(lam, q):
    from . import timelike_volume as tv

    check = cartesian(lam, q, 0.6)
    means = integrate(lam, q, 40)
    np.testing.assert_allclose(check, tv.chord(lam, q, 0.6), atol=1e-9, rtol=0)
    np.testing.assert_allclose(means, tv.moments(lam, q), atol=1e-9, rtol=0)
    if lam == 0 or q == 0:
        u = sqrt(1 - q)
        np.testing.assert_allclose(
            check, (1.6 / u, 2 * np.arccos(0.6)), atol=1e-11, rtol=0
        )
        np.testing.assert_allclose(means, (4 / (3 * u), 4 / 3), atol=1e-11, rtol=0)
