"""Direct proper-distance graph variation and shell control checks."""

import json
from math import asin, pi, sqrt

import numpy as np
from scipy.optimize import brentq

from . import shell_scale as s


def test_blank_shape():
    # Integrate actual wavy rims, with the constant solved anew at each step.
    z, w = np.polynomial.legendre.leggauss(64)
    w *= 2 * pi
    c = sqrt(5 / (16 * pi))
    for radius in s.RADII:
        chi = asin(radius)
        target = 2 * pi * (chi - radius * np.cos(chi))

        def surface(t):
            y = chi + t * c * (3 * z * z - 1)

            def gap(shift):
                a = y + shift
                return w @ ((a - np.sin(a) * np.cos(a)) / 2) - target

            a = y + brentq(gap, -0.01, 0.01, xtol=1e-15)
            r, q = np.sin(a), np.cos(a)
            slope2 = 36 * (c * t) ** 2 * z * z * (1 - z * z)
            normal = np.sqrt(1 + slope2 / r**2)
            meridional = (r * q - 6 * c * t * (1 - 2 * z * z) + 2 * q * slope2 / r) / (
                normal * (r**2 + slope2)
            )
            azimuthal = (r * q + 6 * c * t * z * z) / (normal * r**2)
            area = w * r**2 * normal
            return np.array([area.sum(), area @ ((meridional - azimuthal) ** 2 / 2)])

        h = 0.0002

        def central(t):
            return (surface(t) + surface(-t) - 2 * surface(0)) / t**2

        slopes = (4 * central(h) - central(2 * h)) / 3
        np.testing.assert_allclose(slopes, [4, 24 / radius**2], atol=2e-6, rtol=0)


def test_transfer_and_blind_control():
    receipt = json.loads(s.OUT.read_bytes())
    fresh = s.report()
    for key in ("shell_sha256", "shear_sha256"):
        assert receipt[key] == fresh[key]
    for key in ("pulses", "blank", "inferred", "radii"):
        assert receipt["control"][key] == fresh["control"][key]
    np.testing.assert_allclose(fresh["twelve"], [1, 4, 24], atol=1e-12)
    assert fresh["axes"][1] < 0 and abs(fresh["guide_first_contact"] + 1) < 1e-12
    d = fresh["control"]["blank"]
    eta, zeta, held = s.infer(d)
    assert eta == 2 and zeta == 1 / 96 and abs(held - d[1]) < 1e-12
    shell = json.loads(s.SHELL.read_bytes())
    x = 1 / np.sqrt(1 - s.RADII**2)
    for pulse, arms in zip(
        shell["predictions"], fresh["control"]["pulses"], strict=True
    ):
        source = np.array([v["required_eta_volume_slope"] for v in pulse["shells"][:2]])
        for arm in arms:
            mu = arm["exterior_mass"]
            # From F, the curvature of a plane tangent to a round sphere is (1-F)/r².
            dF = -2 * mu / s.RADII
            weyl_integral = 4 * pi * s.RADII**2 * (-dF / s.RADII**2)
            rhs = source + arm["xi"] * np.diff(s.RADII * x * weyl_integral / 2)
            np.testing.assert_allclose(
                eta * np.array(arm["volume"]), rhs, atol=1e-12, rtol=0
            )
        np.testing.assert_allclose(arms[1]["inward"], 2 * np.array(arms[0]["inward"]))


def test_independent_tidal_rim():
    receipt = json.loads(s.OUT.read_bytes())["control"]["tidal"]

    def reconstruct(row):
        return 4 * pi - row["area"] - row["mean_square"] / 4 + row["bending"] / 2

    for row in receipt:
        for order in (48, 96):
            check = s.tidal(row["t"], order=order)
            np.testing.assert_allclose(
                list(row.values()), list(check.values()), atol=1e-12, rtol=0
            )
            assert abs(reconstruct(check) - row["weyl"]) < 1e-12
    lo, hi = receipt
    assert abs(hi["volume"] - lo["volume"]) < 1e-12
    assert reconstruct(hi) - reconstruct(lo) < -0.22
    h = 1e-5
    # Compare the finite difference with the analytic derivative.
    r = 0.25
    z, w = np.polynomial.legendre.leggauss(64)
    x = sqrt(3) * r * np.sqrt(1 - z * z)
    f = 3 * z * z - 1
    sinc = np.sinc(x / pi)
    dc = -w @ (sinc * f) / (w @ sinc)
    deriv = (
        2
        * pi
        * r
        * r
        * (w @ ((sinc + np.cos(x)) * (f + dc) * f - 36 * sinc * z * z * (1 - z * z)))
    )
    assert deriv < -2.98 * 4 * pi * r * r
    assert (
        abs((reconstruct(s.tidal(h)) - reconstruct(s.tidal(-h))) / (2 * h) - deriv)
        < 1e-8
    )
