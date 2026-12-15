"""Check the constants, the finite-window bound and lack of resolution at small r/L."""

import json
from math import pi
import numpy as np
from scipy.integrate import quad

from . import cap_force as c


def test_round_trip_profiles_and_units():
    assert c.report() == json.loads(c.OUT.read_bytes())
    for L in (1.0, 10.0, 1e4, 1e24):
        for eta in (1.0, 0.01, 30.0):
            for n in (0, 2, 8):
                data = c.trial(0.17, n, L, eta)
                for field in ("means", "from_entropy"):
                    np.testing.assert_allclose(
                        data[field], c.K / (4 * eta), rtol=5e-13, atol=0
                    )
                np.testing.assert_allclose(
                    data["entropy"] + eta * data["area"], 0, atol=2e-14
                )
    # Equal central-time energies, unequal local energies.
    assert (
        abs(
            c.trial(0.125, 0)["integrated_proper"]
            - c.trial(0.2, 2)["integrated_proper"]
        )
        > 0.0001
    )
    assert np.all(c.lapse(c.RADII, 1e24) == 1)


def test_integral_mass_means_without_field_equations():
    for b in (0.375, 0.9):
        r = np.array([0.25, b, 0.97])
        q = c.lapse(r)
        x = 1 / q
        for k in (0.5, 1.0, 3.0, -1.0):

            def m(t):
                return t**3 * (1 + k * t**2)

            def z(a):
                def fun(t):
                    w = c.lapse(t)
                    return 8 * pi * (w - c.lapse(a)) * (3 * t * t + 5 * k * t**4) / w

                return quad(fun, 0, a, epsabs=1e-13, epsrel=1e-13)[0]

            A = -np.array([z(a) / a for a in r])
            actual = c.area_means(r, 1.0, A)
            expected = [
                quad(
                    lambda t: m(np.sqrt(1 - 1 / t**2)), u, v, epsabs=1e-14, epsrel=1e-13
                )[0]
                / (v - u)
                for u, v in zip(x[:-1], x[1:], strict=True)
            ]
            np.testing.assert_allclose(actual, expected, atol=3e-13, rtol=0)
            if k >= 0:
                assert actual[0] < m(b) < actual[1]


def test_finite_caps_and_stable_error_bound():
    r = c.RADII
    q = c.lapse(r)
    err = np.array([0.01, 0.04, 0.02])
    for signs in ((1, -1, 1), (-1, 1, -1), (1, 1, -1)):
        a = err * np.array(signs)
        z = -r * a
        u = np.diff(z / q) / np.diff(1 / q) / (8 * pi)
        v = c.area_means(r, 1.0, a)
        np.testing.assert_allclose(u, v, rtol=2e-14)
        e = c.errors(r, 1.0, 1.0, err)
        assert np.all(abs(v) <= e + 1e-15)
        if signs[0] != signs[1]:
            np.testing.assert_allclose(abs(v), e, rtol=2e-14)


def test_ruler_clock_and_free_release():
    # Direct geodesic acceleration on a static trial. An arbitrary common time normalization cancels.
    mu = 0.01

    def accel(r, t, slip):
        f = 1 - r * r - 2 * t * mu / r
        df = -2 * r + 2 * t * mu / r**2
        # N=(1+t/8) sqrt(F) exp(t*slip*r)
        return -f * (df / (2 * f) + t * slip)

    for r in c.RADII:
        for slip in (0, 0.25):
            step = 0.0001
            measured = (accel(r, step, slip) - accel(r, -step, slip)) / (2 * step)
            expected = -mu / r**2 - (1 - r * r) * slip
            assert abs(measured - expected) < 2e-12
