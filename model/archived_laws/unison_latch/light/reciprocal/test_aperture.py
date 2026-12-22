"""Analytic controls for the conditional continuum calculation. No simulated records."""

from math import log, pi

import numpy as np
import pytest
from scipy.integrate import quad


@pytest.mark.parametrize("length, tilt", [(0.25, 0), (1.8, 0.6), (0.75, -0.95)])
def test_vacuum_spectrum(length, tilt):
    # Tilt the quartic by 1+tilt*s/L. In ordinary time this adds a j3
    # quadrature relative to j2 (an imaginary Fourier part).
    # The two integrals of j_l(z)^2/z are 1/12 and 1/24.
    physical = 225 * (1 / 12 + tilt**2 / 24) / length**4

    # In conformal time u = u0 - tilt*u0', u0 proportional to sech^2.
    def power(omega):
        x = pi * omega
        base = (15 / (2 * length**2)) * x / np.sinh(x)
        return base**2 * (1 + (tilt * omega) ** 2)

    def density(omega):
        return power(omega) * (1 + omega**2) / pi

    def weighted(omega):
        x = pi * omega
        return density(omega) * x / np.tanh(x)

    q = quad(weighted, 0, 14, epsabs=1e-11, epsrel=1e-11)[0]
    norm = quad(density, 0, 14, epsabs=1e-11, epsrel=1e-11)[0]
    assert q == pytest.approx(physical, rel=1e-10)
    if not tilt:
        assert q / norm == pytest.approx(5 / 3)
    # Saturate the permitted variance by choosing the smallest gain.
    gain_sq = q / (12 * pi**2)
    assert q / norm - 1 >= 3 / (256 * pi**2 * gain_sq**2 * length**8)

    # Independent radial integration of b^2/w for a time-asymmetric exposure.
    x, weight = np.polynomial.legendre.leggauss(32)
    r = length * (1 - x) / 2
    k = 15 / (16 * length) * (1 - x**2) ** 2
    dk = -15 / (4 * length**2) * x * (1 - x**2)
    b = 4 / 3 * ((k + r * dk) * (1 + tilt * x) + tilt * r * k / length)
    w = r**3 * (length - r) / length
    assert length / 2 * (weight @ (b**2 / w)) == pytest.approx(16 * norm / 9)


def test_joint_area_minimum():
    # Smooth equality profile for K+D/g, unit radius and unit detector mean.
    x, weight = np.polynomial.legendre.leggauss(64)
    r = (1 - x) / 2
    h = r**2 / (1 + r**2)
    f = h + 2 * r**2 / (3 * (1 + r**2) ** 2)
    mean = (weight * 15 / 16 * (1 - x**2) ** 2) @ f
    h = h / mean
    # Recover independently by the angular integral on the past light cone.
    y = r[:, None] * (1 + x) / 2
    profile = y**2 / (1 + y**2) + 2 * y**2 / (3 * (1 + y**2) ** 2)
    recovered = (profile @ (weight * (1 + x) ** 2)) * 3 / (8 * mean)
    np.testing.assert_allclose(h, recovered, atol=1e-13)
    area = 5 * weight * h**2 * r * (1 - r)
    k = area @ (r**2)
    d = area.sum()
    assert k > 1 / 2 and d > 21 / 20
    assert k + d == pytest.approx(1 / (40 * (log(2) / 2 + pi / 4 - 67 / 60)))
    assert 1.6334 < k + d < 1.6335


def test_second_moment_response():
    x, w = np.polynomial.legendre.leggauss(48)
    r = (1 - x) / 2
    k = 15 / 16 * (1 - x * x) ** 2
    dk = -15 / 4 * x * (1 - x * x)
    assert w @ (dk**2) == pytest.approx(15 / 7)
    assert (w * k * x) @ (7 / 8 * (1 - x) ** 2) == pytest.approx(-0.25)
    # Recover the sharp zero-moment profile in the original time coordinate.
    h = 42 / 5 * r**2 * (1 - r)
    f = h + 14 / 5 * (2 * r**2 - 3 * r**3)
    assert (w * k) @ f == pytest.approx(1)
    assert (w * k * x) @ f == pytest.approx(0)
    assert (5 * w * r * (1 - r)) @ (h**2) == pytest.approx(7 / 5)
    length = 0.25
    b = (w @ (dk**2)) / (4 * pi * length**4)
    v = 25 / (8 * pi**2 * length**4)
    threshold = 3 * v / 4 + np.hypot(v / 4, b)
    assert threshold == pytest.approx(108.920713)
    assert (threshold - v) * (threshold - v / 2) == pytest.approx(b**2)


def test_two_actual_offers():
    from . import beam, sky_flux

    label, seed, info, tape = next(sky_flux.inputs())
    assert (label, seed) == ("held", 202612919)
    history = sky_flux.history(info, tape)
    m = np.array([row["mean"] for row in history["records"]])
    w = sky_flux.sky.instrument(info)[0][:, sky_flux.DIPOLES]
    z = ((tape["lo"] - tape["hi"]) / 2) @ w
    assert z.shape == (37, 6)
    assert (z**2).sum() / 3 == pytest.approx(186.62945)
    assert (m * z).sum() == pytest.approx(20.917093)
    assert 14 / 15 * (m**2).sum() == pytest.approx(358.777397)
    for sign, score in [(-1, 5.747303), (1, 2.261121)]:
        alternative = sign * m / 4
        assert -sky_flux.compare(alternative, z)["log_ratio"] == pytest.approx(score)
    assert 2 * beam.quantum_windows(64)[1] < 108.92
