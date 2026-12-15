"""Independent changes of metric and source with actual fixed-volume trimming."""

import json
from math import asin, cos, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import sympy as sp

from . import cap_curvature as c


def test_reference_slope_and_normalization():
    data = json.loads(c.OUT.read_bytes())
    assert data == c.report()
    assert data["measured_curvature"] is None and data["measured_stress"] is None
    # Independent integration from area and volume of the reference ball.
    length = 2.5
    for x in (0.1, 0.5, 0.9, 0.99999):
        a = x * length
        n = sqrt(1 - x * x)
        expected = 4 * pi * length**4 * (x**3 / 3 - n * (asin(x) - x * n) / 2) / x
        np.testing.assert_allclose(
            c.weight(length, a, lambda r: 1), expected, rtol=1e-11
        )
    x = sp.symbols("x")
    n = sp.sqrt(1 - x**2)
    m = (x**3 / 3 - n * (sp.asin(x) - x * n) / 2) / x
    assert sp.limit(m / x**4, x, 0) == sp.Rational(1, 15)
    assert m.subs(x, 1) == sp.Rational(1, 3)


def test_nonround_metric_and_hidden_direction():
    # gamma -> (1+t*phi)^2 gamma. An l=1 harmonic and an l=2 harmonic on S^3.
    chi, mu = sp.symbols("chi mu", real=True)
    quad_mode = sp.sin(chi) ** 2 * (3 * mu**2 - 1) / 2
    phi = -sp.Rational(1, 6) + sp.cos(chi) / 10 + quad_mode / 5
    lap = sp.diff(sp.sin(chi) ** 2 * sp.diff(phi, chi), chi) + sp.diff(
        (1 - mu**2) * sp.diff(phi, mu), mu
    )
    dg = -2 * lap / sp.sin(chi) ** 2 - 6 * phi
    assert sp.trigsimp(dg - 1 - 2 * quad_mode) == 0
    assert sp.integrate(quad_mode, (mu, -1, 1)) == 0

    # Direct area and volume from the perturbed metric. Change the angular
    # boundary to recover exactly the original volume on each arm.
    nodes, weights = np.polynomial.legendre.leggauss(5)
    shift = sp.lambdify((chi, mu), phi, "numpy")
    length = 1.7
    for x in (0.4, 0.7, 0.97):
        angle = asin(x)
        target = 2 * pi * length**3 * (angle - x * cos(angle))

        def area(t):
            def shell(z, power):
                return (
                    2
                    * pi
                    * length**2
                    * sin(z) ** 2
                    * (weights @ (1 + t * shift(z, nodes)) ** power)
                )

            rim = brentq(
                lambda y: length * quad(lambda z: shell(z, 3), 0, y)[0] - target,
                0,
                pi / 2,
                xtol=1e-15,
            )
            return shell(rim, 2)

        t = 1e-4
        derivative = (area(t) - area(-t)) / (2 * t)
        predicted = -c.weight(length, x * length, lambda r: 1 / length**2)
        assert predicted < 0 and abs(derivative - predicted) < 1e-7


def test_spherical_material_and_wrong_register():
    # Vary F=q^2-t[(r/L)^2-.4(r/L)^4]. The test source is specified
    # separately and compared through the entropy weight on the same caps.
    length = 2.25
    eta = 0.33
    slope = 0.017
    for a in [0.6, 1.3, 2.1]:

        def dv(r):
            x = r / length
            return 2 * pi * r**2 * (x * x - 0.4 * x**4) / (1 - x * x) ** 1.5

        volume = quad(dv, 0, a, epsabs=1e-13)[0]

        def matter(r):
            return eta / (2 * pi * length**2) * (3 - 2 * (r / length) ** 2)

        entropy = 2 * pi * c.weight(length, a, matter)
        assert entropy > 0

        def residual(s, b):
            ds, da = c.trim(length, a, s, b, volume)
            return ds + eta * da

        fixed_area = entropy + slope * volume
        assert abs(residual(fixed_area, slope)) < 1e-12
        assert residual(fixed_area, 0) > 1e-5
        assert residual(fixed_area - 2 * entropy, slope) < -1e-4
        # A signed material redistribution invisible at this one radius.
        ref = c.weight(length, a, lambda r: r**2) / c.weight(length, a, lambda r: 1)

        def hidden(r):
            return r**2 - ref

        assert (
            abs(
                c.weight(length, a, lambda r: 1 + hidden(r))
                - c.weight(length, a, lambda r: 1)
            )
            < 1e-11
        )
        assert c.weight(length, a / 2, hidden) < -1e-5
