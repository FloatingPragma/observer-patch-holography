"""A finite smooth annulus on null planes and a pulse outside the two templates."""

from math import exp, log, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss

from . import compact_current as pulse

R0, R1 = 1 / 128, 1 / 32
WIDE = pulse.WIDTHS[0]
A, B = (log(1 + d / pulse.M0) for d in (-WIDE, WIDE))


def test_compact_support_with_extra_fourier_collar():
    # Uniform on the receiver domain. The earlier light cone of each central
    # event can reduce m-r by at most 2 sqrt(3) R.
    lo = 0.5 * exp(A - 0.005) / 3 - 2 * sqrt(3) * R1
    hi = 0.5 * exp(B + 0.005)
    assert 0.05 < lo and hi < 0.516
    assert hi * 2 / 3 < 0.5 - WIDE  # max (1-x)/(1+x) = 2/3


def test_bulk_sensor_on_plane_waves():
    # Divide out the temporal Fourier factor. Integrate the compact bulk
    # smearing directly in angle and radius, without the spherical mean rule.
    z, weights = leggauss(144)
    half = (R1 - R0) / 2
    radius = R0 + (z + 1) * half
    bell = pulse.bump(z)
    b = bell / (half * (weights @ bell))
    db = -2 * z * b / (half * (1 - z * z) ** 2)
    for omega in (0, 7, -28, 160, 512):
        wave = np.exp(1j * omega * np.outer(radius, 1 + z))
        radial = -half * weights * radius * (wave @ (weights / 2))
        assert abs(radial @ (db + 2j * omega * b) - 1) < 1e-10
        if omega == 160:
            assert abs(radial @ db - 1) > 0.5


def fourier(b, n, order):
    # v=.5+t and dz=dt/v, g=v h_b. Pair real sine/cosine as ±k.
    z, w = leggauss(order)
    t = b * z
    v = t + pulse.M0
    h = pulse.odd(t, b)
    hp = pulse.bump(z) * (1 - 2 * z**2 / (1 - z**2) ** 2) / b**2
    norm_grad = b * (w @ (v * (h + v * hp) ** 2))
    freq = 2 * pi * np.arange(-n, n + 1) / (B - A)
    coeff = b * np.exp(-1j * np.outer(freq, np.log(2 * v) - A)) @ (w * h)
    power = pi * np.vdot(coeff, coeff).real / (B - A)
    bound = pi * ((B - A) / (2 * pi * (n + 1))) ** 2 * norm_grad
    return power, bound


def test_third_width_with_a_shape_independent_bank():
    b = 1 / 240
    total = pulse.M0 * pulse.energy(b)[0]
    for n in (2, 12, 32):
        observed, allowance = fourier(b, n, 180)
        np.testing.assert_allclose(
            (observed, allowance), fourier(b, n, 256), atol=1e-9, rtol=0
        )
        assert 0 < total - observed < allowance
    assert 0.999 < observed / total < 1
