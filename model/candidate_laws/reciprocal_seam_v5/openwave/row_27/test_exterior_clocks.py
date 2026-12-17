"""Compare the analytic variation with shooting null rays to a fixed receiver."""

import json
from math import asin, exp, log, sqrt, tan
from pathlib import Path

from flint import arb, ctx
from scipy.integrate import quad
from scipy.optimize import brentq

from . import exterior_clocks as c


def test_analytic_receipt():
    saved = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    assert c.receipt() == saved
    # Algebraic endpoints, computed independently of the fitted ray.
    with ctx.workprec(160):
        u, v = arb(3) / 4, arb(7) / 8
        b2 = arb(27) / 28
        z0, z1 = 1 / v, 1 / u
        y0, y1 = ((1 + b2 - b2 * z * z).sqrt() for z in (z0, z1))
        average = (
            ((1 + b2) * (1 / y1 - 1 / y0) + y1 - y0)
            * (1 + b2)
            / (b2 * (z1 / y1 - z0 / y0))
        )
        a = arb(3).sqrt() * (average - arb(64) / 21)
        b = (1 / y0**2 - 1).sqrt() * (average - arb(512) / 105)
        assert arb(".0078970487") < b - a < arb(".0078970489")
        for name, exact in zip(
            ("launch", "received", "net_turn"), (a, b, b - a), strict=True
        ):
            assert abs(exact - arb(str(saved["unit_loading_slopes"][name]))) < arb(
                "5e-11"
            )
        # W=16t²(1−t)² in reciprocal radius. Its uniform mean is 8/15.
        weight = (z1 / y1 - z0 / y0) / (1 + b2)
        assert arb(3).sqrt() * 8 * (z1 - z0) / (15 * y0**3 * weight) > arb(".447")


def shoot(e, mass, bump):
    """One smooth completion at finite e. No derivative formula in this replay."""
    u, v = c.U, c.V

    def f(x):
        return 1 - x * x - 2 * e * mass / x

    def lapse(x):
        t = (1 / x - 1 / v) / (1 / u - 1 / v)
        return sqrt(f(x)) * exp(e * bump * 16 * t * t * (1 - t) ** 2)

    angle = c.prediction()["reference"]["separation"]

    def sweep(b):
        def integrand(x):
            q = b * lapse(x) / x
            return q / (x * sqrt(f(x) * (1 - q * q)))

        return quad(integrand, u, v, epsabs=1e-13, epsrel=1e-13)[0] - angle

    b = brentq(sweep, 0, 0.98 * u / lapse(u), xtol=1e-14)
    alpha, beta = (asin(b * lapse(x) / x) for x in (u, v))
    # Both endpoint derivatives of the added profile vanish.
    return [
        u - e * mass / u**2,
        v - e * mass / v**2,
        log(lapse(v) / lapse(u)),
        alpha,
        beta,
        beta - alpha + angle,
    ]


def test_transfer_loading_and_pressure_control():
    step = 2**-17

    def slopes(mass, bump):
        return [
            (x - y) / (2 * step)
            for x, y in zip(
                shoot(step, mass, bump), shoot(-step, mass, bump), strict=True
            )
        ]

    expected = c.prediction()["unit_loading_slopes"]
    for mass in (0, 1):
        vacuum = slopes(mass, 0)
        for x, y in zip(vacuum, expected.values(), strict=True):
            assert abs(x - mass * y) < 2e-8
        other = slopes(mass, 1)
        assert other[:3] == vacuum[:3]
        assert other[3] < vacuum[3] - 0.447 and other[4] < vacuum[4]
        # The two endpoint angular changes are not independent of the clock.
        for y in (vacuum, other):
            assert (
                abs(
                    y[4] / tan(c.prediction()["reference"]["received"])
                    - y[3] / tan(c.ALPHA)
                    - y[2]
                )
                < 2e-8
            )
