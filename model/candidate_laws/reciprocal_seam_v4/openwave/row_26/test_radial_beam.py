"""Use direct azimuth integrations instead of the curvature and area formulas."""

import json
from math import sqrt
import numpy as np
import pytest
from scipy.integrate import quad
from . import radial_beam as rb


def angular(u, v, sine, m, n):
    # Complex-step differentiation at fixed launch angle. The end screen is
    # perpendicular to the beam. Compare equal small angles at launch.
    d = 1e-20j

    def lapse(r):
        return np.sqrt(1 - r * r) * np.exp(d * n(r))

    b = sine * u / lapse(u)

    def c(r):
        return np.sqrt(1 - (b * lapse(r) / r) ** 2)

    def integrand(r):
        return lapse(r) / np.sqrt(1 - r * r - 2 * d * m(r) / r) / r**2

    def integrate(f):
        # Integrate the slope in units of the complex step. Otherwise the
        # absolute quadrature tolerance swallows the whole imaginary part.
        real = quad(lambda r: f(r).real, u, v, epsabs=1e-12, epsrel=1e-12)[0]
        slope = quad(lambda r: f(r).imag / d.imag, u, v, epsabs=1e-12, epsrel=1e-12)[0]
        return real + d * slope

    angle = b * integrate(lambda r: integrand(r) / c(r))
    db = integrate(lambda r: integrand(r) / c(r) ** 3)
    shape = np.log(c(u) * c(v) * b * db / np.sin(angle))
    assert abs(shape.real) < 1e-12
    return angle.imag / d.imag, n(v) - n(u), shape.imag / d.imag


def test_curved_band():
    # A polynomial input on which neither the mass nor the lapse follows
    # the target profile. Optical curvature from the two sectional curvatures.
    def m(r):
        return r**3 * (1 + 2 * r)

    def n(r):
        return 2 - 3 * r + r**3

    def D(r):
        return r**2 * ((1 - r * r) * (-3 + 3 * r * r) + 2 * m(r) / (1 - r * r))

    def kdiff(r):
        f = 1 - r * r
        df = -2 * m(r) / r
        dfp = -4 * r - 12 * r * r
        da = D(r) / r**2
        dap = 12 * r * (1 - r * r) + (6 * r * r + 16 * r**3) / f + 4 * r * m(r) / f**2
        return (-df / r**2 + dfp / (2 * r) + da / r - dap + r / f * (da - dfp / 2)) / 6

    for u, v, sine in [
        (0.1, 0.23, 0.15),
        (0.25, 0.5, 0.5),
        (0.23, 0.82, 0.79),
        (0.44, 0.87, 0.91),
    ]:
        a, b, s = angular(u, v, sine, m, n)
        record = rb.readings(u, v, sine, m, kdiff, a, b, s)
        assert record["shape_from_local_H"] == pytest.approx(s, abs=3e-12)
        _, _, fn = rb.band(u, v, sine)
        for index, method in ((0, "landing"), (3, "shape")):
            assert min(fn(r)[index] for r in np.linspace(u, v, 100, endpoint=False)) > 0
            integral = quad(lambda r: fn(r)[index] * D(r), u, v)[0]
            for prefix, power in (("D", 0), ("inward", 2)):
                den = quad(lambda r: fn(r)[index] * r**power, u, v)[0]
                assert record[prefix + "_from_" + method] == pytest.approx(
                    integral / den, abs=2e-11
                )


def test_unit_and_isotropic_arms():
    saved = json.loads(rb.OUT.read_bytes())
    assert rb.report()["scope"] == saved["scope"]
    for row in saved["bands"]:
        u, v = row["rims"]

        def mass(_r):
            return 1

        def n(r):
            return -1 / (r * (1 - r * r))

        def iso(r):
            c = 2 * (1 / u - 1 / v) / (1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u))
            return n(r) + c / sqrt(1 - r * r) + 2 / r

        for case, lapse, key in (
            ("predicted", n, "landing"),
            ("isotropic", iso, "landing_isotropic"),
        ):
            a, b, s = angular(u, v, 0.5, mass, lapse)
            np.testing.assert_allclose(
                [a, b, s],
                [row[key], row["rate"], row[case]["measured_shape"]],
                atol=2e-12,
                rtol=0,
            )
            new = rb.controls(u, v, 0.5)
            for k, x in row[case].items():
                assert x == pytest.approx(new[case][k], abs=2e-12)
        assert row["predicted"]["D_from_landing"] == pytest.approx(1)
        assert row["predicted"]["D_from_shape"] == pytest.approx(1)
    for input in [
        (0, 0.3, 0.1),
        (0.3, 0.3, 0.1),
        (0.7, 1, 0.5),
        (0.2, 0.3, 0),
        (0.2, 0.3, 1),
    ]:
        with pytest.raises(ValueError):
            rb.band(*input)


def test_one_or_two_changes_of_sign():
    record = json.loads(rb.OUT.read_bytes())["two_angles"]
    u, v = record["rims"]
    _, a, c = record["quadratic"]
    roots = np.sort(np.roots(record["quadratic"]))
    assert u < roots[0] < roots[1] < v
    x = record["linear_root"]

    def mass(_r):
        return 1

    def n(r):
        return -1 / (r * (1 - r * r))

    def j(r):
        return np.arctanh(r) - 1 / r

    def lnr(r):
        return np.log(r / np.sqrt(1 - r * r))

    def first(r):
        return n(r) + lnr(r) - x * j(r)

    def second(r):
        return n(r) + np.arctanh(r) + a * lnr(r) + c * j(r)

    for launch in record["launches"]:
        for lapse, error in (
            (n, 0),
            (first, launch["linear_D_error"]),
            (second, launch["quadratic_D_error"]),
        ):
            phi, _, _ = angular(u, v, launch["sine"], mass, lapse)
            assert phi == pytest.approx(
                launch["landing"] + error * launch["angle_per_D"], abs=3e-12
            )
    one, two, three = record["launches"]
    assert one["linear_D_error"] == 0 and two["linear_D_error"] < -1e-3
    assert abs(one["quadratic_D_error"]) + abs(two["quadratic_D_error"]) < 1e-14
    assert abs(three["quadratic_D_error"]) > 1e-6
    grid = np.linspace(u, v, 201, endpoint=False)
    low, high = (rb.band(u, v, row["sine"])[2] for row in (one, two))
    assert np.max(np.diff([high(r)[0] / low(r)[0] for r in grid])) < 0
