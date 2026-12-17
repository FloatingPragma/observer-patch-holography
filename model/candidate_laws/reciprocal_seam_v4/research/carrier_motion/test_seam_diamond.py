"""Independent checks of the surface reconstruction in a finite clock interval.

The tests concern a limiting free scalar. They do not simulate a physical
contact capable of taking arbitrarily high tangential derivatives.
"""

from decimal import Decimal, localcontext
from math import factorial, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander


def test_time_support_and_missing_moments():
    # Three spacetime samples in the open diamond. For every angular
    # degree the lower delay moments must vanish separately.
    u, w = leggauss(64)
    Y = legvander(u, 12).T
    for t, z in ((0.0, 1.0), (0.25, -1.25), (-0.6, 0.8)):
        s = t - z * u
        assert max(abs(s)) < 2.1
        for j in range(12):
            p = (s / 2.1) ** j
            assert np.max(abs(Y[j + 1 :] @ (w * p))) < 3e-14


def test_reconstruct_translated_test_and_mirror_from_axis():
    # Fourier transforms of the compact time primitives after integrating
    # Rodrigues' formula by parts. No spherical Bessel function oracle.
    axis = np.array([-1.0, -0.88, -0.625, 0.0, 0.375, 0.81, 1.0])
    harmonics = legvander(axis, 160)
    for E in (0.5, 1.0, 3.0, 12.0, 24.0, 48.0):
        # Integrate the cosine series against (1-u^2)^l exactly term by
        # term, rounding the beta moment recurrence to 64 digits. Direct
        # double quadrature loses precision in the upper part of the band.
        terms = []
        with localcontext() as ctx:
            ctx.prec = 64
            x = Decimal(E)
            lead = Decimal(1)
            for l in range(161):
                term = value = lead
                for j in range(1, 181):
                    term *= -x * x / (2 * j * (2 * l + 2 * j + 1))
                    value += term
                terms.append(float(value) * (1j ** (l % 4)))
                lead *= x / (2 * l + 1)
        square = harmonics[:, ::2] @ terms[::2]
        normal = harmonics[:, 1::2] @ terms[1::2]
        assert np.max(abs(square + normal - np.exp(1j * E * axis))) < 2e-11
        assert np.max(abs(square - normal - np.exp(-1j * E * axis))) < 2e-11
        assert np.max(abs(normal)) > 0.45


def test_uniform_integrated_error():
    # Radial norm with normalized angular measure. Include the entire
    # positive spectrum. No loss term for an artificial frequency window.
    band = 48**162 / (sqrt(2) * factorial(161))
    remainder = 12 / sqrt(22) * 4**-11
    assert band + remainder < 6.1e-7
