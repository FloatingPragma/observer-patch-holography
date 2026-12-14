"""Synthetic spherical rays. All speed calibration comes from the local guide.
No measured flight, metric or volume on that guide is assumed."""

import json

import numpy as np
from numpy.polynomial.legendre import leggauss

from ..row_27 import dispersion_survey as survey
from . import speed_area


def integrate(cal, t, b, n=48):
    """Integrate along n launch directions and n points on each half-ray."""
    k0, w0 = cal["k"], cal["omega"]
    radius = np.exp(0.17 * t)

    def medium(x):
        # x = r/R. The rim clock has unit lapse and the centre is regular.
        g = 1 + t * x**2 * (0.5 + 0.1 * x**2)
        lapse = np.exp(0.2 * t * (1 - x**2) * (1 + 0.3 * x**2))
        w = (b + w0) / lapse - b
        assert np.all((0 < w) & (w < np.pi / 2))
        k = np.arccos(2 * np.cos(w) - 1)
        v = np.sin(k) / (2 * np.sin(w))
        dk = (b + w) * 0.2 * t * x * (1.4 + 1.2 * x**2) / v
        dy = (k + x * dk) / k0
        assert np.min(dy) > 0
        return g, lapse, v, x * k / k0, dy

    u, weight = leggauss(n)
    u, weight = (u + 1) / 2, weight / 2
    theta = u[:, None] * np.pi / 2
    a, limit = np.sin(theta), np.cos(theta)
    # z=sqrt(y²−a²) starts at the turning point. Invert y(x) by Newton.
    y = np.hypot(a, limit * u)
    x = y.copy()
    for _ in range(6):
        *_, value, dy = medium(x)
        x -= (value - y) / dy
    g, lapse, v, value, dy = medium(x)
    assert np.max(abs(value - y)) < 3e-15
    time = 2 * radius * limit * ((g / (lapse * v * dy)) @ weight[:, None])
    # Integrate the straight-ray term a/(a²+z²) analytically near a=0.
    angle = (
        np.pi
        - 2 * theta
        + 2 * limit * ((a / y**2 * (g * y / (x * dy) - 1)) @ weight[:, None])
    )
    da = np.pi / 2 * weight[:, None] * limit
    rays = np.array([(2 * a * time * da).sum(), (3 * a**2 * angle * da).sum()])

    # Independent radial quadrature at a different order.
    x, weights = leggauss(31)
    x = (x + 1) / 2
    g, lapse, v, y, _ = medium(x)
    radial = np.array(
        [
            2 * radius * (weights @ (g * y**2 / (lapse * v))),
            2 * (weights @ (g * y**3 / x)),
        ]
    )
    return rays, radial


def test_volume_from_rays():
    raw = json.loads(survey.OUT.read_bytes())
    assert abs(raw["transfer"] - 0.5) < 1e-14
    c1, c2, c3 = [row["calibration"] for row in raw["records"]]
    inverse = json.loads(speed_area.OUT.read_bytes())
    d1, d2 = c1["elasticity"], c2["elasticity"]
    h = 0.0005
    for b in (0, 0.37):
        slopes = []
        for c in (c1, c2, c3):
            rays, radial = integrate(c, 0.25, b)
            np.testing.assert_allclose(rays, radial, atol=2e-12, rtol=0)
            # Fourth-order centred fractional slopes at flat reference.
            samples = np.array([integrate(c, i * h, b)[0] for i in (-2, -1, 1, 2)])
            slopes.append(np.array([1, -8, 8, -1]) @ np.log(samples) / (12 * h))
        (t1, j1), (t2, j2), (t3, j3) = slopes
        inferred = (3 * (t1 - t2) + (d1 - 2) * j1 - (d2 - 2) * j2) / (d1 - d2)
        # V/R³ = 4π ∫ x²g dx. The normalized slope is 3(.5/5+.1/7).
        assert abs(inferred - 12 / 35) < 2e-10
        assert abs(3 * (t1 - t2) / (d1 - d2) - 12 / 35) > 0.1

        # n = 3∫x² δlog(N) dx = .6(1/3 - .7/5 - .3/7).
        lapse = 79 / 875
        truth = np.array([12 / 35, 0.17, lapse, b * lapse])
        first = np.array([j1, t1, j2, t2])
        recovered = np.array(inverse["solve"]) @ first
        held = np.array(inverse["held_weights"]) @ first
        angular = np.array(inverse["angle_only"]) @ [j1, j2, j3]
        np.testing.assert_allclose(recovered, truth, atol=2e-10, rtol=0)
        np.testing.assert_allclose(held, [j3, t3], atol=2e-10, rtol=0)
        np.testing.assert_allclose(angular, truth[[0, 2, 3]], atol=3e-10, rtol=0)
