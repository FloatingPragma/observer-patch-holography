"""Independent radial integrations, finite-cap calibration and controls."""

import json
from math import log, sqrt

from flint import arb, ctx
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from . import cap_stationarity as c


def integrate(fun, x):
    return quad(fun, 0, x, epsabs=1e-13, epsrel=1e-13)[0]


def test_entropy_and_record_boundary():
    receipt = json.loads(c.OUT.read_bytes())
    assert c.report() == receipt
    assert all(
        receipt[k] is None
        for k in ("measured_area", "measured_volume", "measured_echo")
    )
    m = np.array(receipt["source"]["entropy_nats"]) / c.q.SCALE
    np.testing.assert_allclose(
        m, log(5 / 3) / 7 * np.array([[1, 0], [1, 1]]), atol=5.1e-13, rtol=0
    )


def test_one_shell_ambiguity_and_two_shell_prediction():
    for s in (0.2, 0.35, 0.5, 2 / 3):
        x = sqrt(s)
        y = x / sqrt(2)

        def n(t):
            return sqrt(1 - t * t)

        v, _, q, u = c.vacuum(x)
        assert abs(integrate(lambda t: t * t / n(t), x) - v) < 1e-14
        assert abs(integrate(lambda t: 1 / n(t) ** 2, x) - u) < 1e-14
        hidden = c.null_echo(x)
        assert abs(c.echo(x) @ hidden) < 1e-15
        assert c.echo(y) @ hidden < 0
        assert c.volumes(x) @ hidden > 0
        for a, b in (hidden, (1, 0), (0, 1), (-0.2, 0.3)):

            def change(t):
                return a * t * t + b * t**4

            def delay(t):
                return integrate(lambda r: change(r) / n(r) ** 2, t)

            d = integrate(lambda r: r * r * change(r) / n(r), x)
            measured = np.array([delay(x), delay(y)])
            assert abs(c.invert(x, y) @ measured - d) < 1e-14

            # Actually trim the radius and remeasure its area, holding V exact.
            def moved(t):
                def volume(r):
                    return (
                        integrate(lambda z: z * z * (1 + t * change(z)) / n(z), r) - v
                    )

                return brentq(volume, x * 0.9, x * 1.1, xtol=1e-15) ** 2

            eps = 0.0001
            assert abs((moved(eps) - moved(-eps)) / (2 * eps) + 2 * q * d / x) < 1e-9


def test_sign_enclosures_at_half_sky():
    with ctx.workprec(150):
        x = arb(2).sqrt() / 2
        t = x.atanh() - x
        a = (t - x**3 / 3) / t
        j2 = (arb.pi() / 4 - x * x) / 2
        j4 = (3 * j2 - x**4) / 4
        j6 = (5 * j4 - x**6) / 6
        d = j6 - a * j4
        assert arb(".0018563319076") < d < arb(".0018563319078")
        y = arb(1) / 2
        u = y.atanh() - y
        change = 2 * ((1 - a) * u - y**3 / 3)
        assert arb("-.016644960781") < change < arb("-.016644960780")
        assert t * (u - y**3 / 3) - u * (t - x**3 / 3) < 0


def test_integrated_comparisons_separate_clock_and_echo():
    # Test independent, smooth changes to lapse and radial proper length.
    for x in (sqrt(0.2), sqrt(0.5), sqrt(2 / 3)):
        for q1, q2, a, b in ((1, 0, 0, 0), (0.1, -0.3, 0, 0.4), (0, 0, 0.6, -0.4)):

            def n(y):
                return sqrt(1 - y * y)

            def clock(y):
                return q1 * y * y + q2 * y**4

            def radial(y):
                return a * y * y + b * y**4

            def du(z):
                return integrate(lambda y: radial(y) / n(y) - clock(y) / n(y) ** 3, z)

            direct = integrate(lambda y: y * y * radial(y), x)
            weighted = x * x * n(x) * du(x) + integrate(
                lambda y: y * y * clock(y) / (1 - y * y)
                - y * (2 - 3 * y * y) / n(y) * du(y),
                x,
            )
            assert abs(direct - weighted) < 2e-14
            bound_u = integrate(lambda y: y * (2 - 3 * y * y) / n(y), x)
            bound_q = integrate(lambda y: y * y / (1 - y * y), x)
            assert abs(bound_u - x * x * n(x)) < 1e-14
            assert abs(bound_q - c.echo(x)[0]) < 1e-14
