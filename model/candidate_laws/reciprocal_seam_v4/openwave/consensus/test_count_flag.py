"""Cross-check the binary detector, thermal weights and entropy slope."""

import json
from math import pi, sinh

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from . import count_flag as c


def test_thermal_derivative_from_all_replies():
    for n in (0.002, 0.17, 1.0, 13.0):
        k = np.arange(3000)
        base = (n / (1 + n)) ** k / (1 + n)
        d = base * (k - n) / (n * (1 + n))
        for m in (2, 4, 5, 8, 16):
            p = np.bincount(k % m, weights=base)
            slope = np.bincount(k % m, weights=d)
            measured = -slope @ np.log(p)
            assert abs(measured - c.weight(n, m)) < 1e-12
        # Zero vs nonzero is a different question from parity.
        assert abs(c.weight(n, 2) - np.log1p(1 / n) / (1 + n) ** 2) > 1e-5


def test_signed_contrast():
    data = json.loads(c.OUT.read_text())
    for record, j in zip(data["finite_bins"], c.LEVELS, strict=True):
        check = c.panel(j)
        assert check["modes"] == record["modes"]
        for x, y in zip(record["records"], check["records"], strict=True):
            for k, v in x.items():
                assert abs(y[k] - v) < 2e-10
    for a, bits in zip(data["finite_bins"][-1]["records"], c.BITS, strict=True):
        m = 2**bits

        def kernel(x):
            return (
                16 * pi**3 * x**4 * (sinh(pi * x) ** -2 - m**2 * sinh(m * pi * x) ** -2)
            )

        val = quad(kernel, 0, 12, epsabs=1e-12, epsrel=1e-12)[0]
        assert abs(val - (1 - m**-3) * 8 * pi**2 / 15) < 1e-11
        assert abs(val - a["slope"]) < 1.3e-6


def test_four_pulses_are_conditional_linear_kicks():
    q = np.array([[0.3, 1j], [-1j, -0.2]])
    r = 7
    k = 0.6
    tx = 1j * np.sqrt(k / (8 * r)) * np.kron(c.X, q)
    ty = 1j * np.sqrt(k / (8 * r)) * np.kron(c.Y, q)

    def direct(x, y):
        return expm(x) @ expm(y) @ expm(-x) @ expm(-y)

    real = np.linalg.matrix_power(direct(tx, ty) @ direct(-tx, -ty), r)
    np.testing.assert_allclose(real, c.shear(q, k, r), atol=1e-13, rtol=0)


def test_finite_detector_and_wrong_quadrature():
    report = c.report()
    stored = json.loads(c.OUT.read_text())
    for a, b in zip(report["simulations"], stored["simulations"], strict=True):
        p = np.array(a["frequencies"])
        np.testing.assert_allclose(p, b["frequencies"], atol=2e-10, rtol=0)
        np.testing.assert_allclose(p.sum(axis=0), 1, atol=1e-10, rtol=0)
        if a["rounds"] == 256:
            assert a["max_wrong"] < 0.002
        if a["rounds"] == 4:
            assert a["max_wrong"] > 0.87
    assert max(np.diag(report["same_quadrature"])) < 0.60
    np.testing.assert_allclose(
        report["same_quadrature"], stored["same_quadrature"], atol=2e-10, rtol=0
    )
