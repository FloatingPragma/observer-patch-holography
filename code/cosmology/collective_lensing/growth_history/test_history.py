"""Independent checks of the full covariance and rational history bounds."""

from fractions import Fraction as Q
import math

import numpy as np
import pytest
from scipy.integrate import quad

from .. import measure as parent
from . import certify, projection


def test_covariance_fourier_pair_and_normalization():
    r, c = projection.overlap_table(128, 8193)
    for q in [0.0, 0.5, 2.0, 8.0]:
        transformed = 4 * np.pi * np.trapezoid(r * r * c * np.sinc(q * r / np.pi), r)
        direct = parent.angular_window(np.array([q]), 96)[0]
        assert abs(transformed - direct) < 2e-6
    assert np.all(c >= 0)


def test_rational_distance_is_lower_than_independent_quadrature():
    z = 0.21
    h = 0.6736
    om = 0.143
    orr = 0.0000418
    vac = h * h - om - orr
    value = (
        299792.458
        / 100
        * quad(
            lambda x: 1 / math.sqrt(om * (1 + x) ** 3 + orr * (1 + x) ** 4 + vac),
            0,
            z,
            epsabs=1e-12,
        )[0]
    )
    lower = float(certify.distance_lower(Q(21, 100)))
    assert lower < value and value - lower < 0.2


def test_unsubdivided_false_cone_certificate_is_rejected():
    _, B, _ = certify.inputs()
    with pytest.raises(AssertionError):
        certify.polynomial_certificate(B, ["L"])


def test_broad_radial_bumps_preserve_declared_normalization():
    for theta in [0.006, 0.025]:
        a = math.exp(-0.5) / theta
        b = math.exp(0.5) / theta
        total = quad(
            lambda x: float(projection.intensity(x, [theta], [1.0])), a, b, epsabs=1e-11
        )[0]
        assert abs(total - 1) < 1e-10
