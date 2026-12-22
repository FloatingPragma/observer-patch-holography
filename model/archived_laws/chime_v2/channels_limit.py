"""A continuum check of the long-filter step. No finite-sphere data enter."""

from math import factorial, gamma

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import roots_legendre


def _third(order):
    # Time weighting exp(-|E|) at one spatial point. Fold w and 1-w together.
    a, weight = roots_legendre(order)
    t = (1 + a) / 2
    w = t**3 / 2
    dw = weight * 3 * t * t / 4

    def beta(q):
        return (1 - q) ** 3 * (1 + q) * 10 / 3

    x_density = dw * np.stack([2 * np.ones_like(w), beta(w) + beta(1 - w)])
    lengths = np.array([0.0, 1.0, 10.0, 100.0])
    z = np.exp(1j * np.pi / 6)

    def integrand(r):
        # Rotate the u contour by pi/6. The cubic becomes real and nonpositive.
        u = z * r
        scale = np.array([4 * u**2, 64 * u**5 / factorial(5)])
        phase = np.exp(-3 * lengths[:, None] * r**3 * w * (1 - w))
        return ((phase @ x_density.T) * (z * np.exp(-2 * u) * scale)).real

    result, error = quad_vec(integrand, 0, 45, epsabs=1e-11, epsrel=1e-11)
    np.testing.assert_allclose(result[0], 1.0, rtol=1e-11)
    return result, float(error)


def audit():
    a, err = _third(80)
    b, err2 = _third(144)
    np.testing.assert_allclose(a, b, atol=1e-9, rtol=0)
    # A coarse analytic stationary-phase bound from splitting at w=1/2.
    return dict(
        lengths=[0, 1, 10, 100],
        third_ratio_alpha_beta=b.tolist(),
        quadrature_drift=float(np.max(np.abs(a - b))),
        integration_error_estimate=max(err, err2),
        inverse_sqrt_constants=[
            8 * height * 2**1.5 * gamma(m - 1.5) / (np.sqrt(3) * gamma(m))
            for height, m in [(2.0, 3), (10 / 3, 6)]
        ],
    )
