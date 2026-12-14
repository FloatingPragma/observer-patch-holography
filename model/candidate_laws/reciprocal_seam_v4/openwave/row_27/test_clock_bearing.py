"""Source checks and independent nonlinear null travel on fixed areal stations."""

import json
from math import asin, exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad

from . import clock_bearing as c
from ..row_26.history_check import compare


def test_source_and_budget():
    record = json.loads(c.OUT.read_bytes())
    compare(c.read(), record, ("scores", "radial", "tilted", "azimuth", "bend"))
    assert record["surveyed_radial_scores"] is record["observed_bearing"] is None
    assert record["observed_tilted_delay"] is None
    action = json.loads(c.shell_action.OUT.read_bytes())
    s = c.shell_action.r.f.st.src.o.patch.prepare()[0]
    changes = {}
    for address, data in action["pulse"].items():
        q = data["score_change"] / action["unit"]
        changes[address] = q
        residual = record["eta_L2_times_residual"][address] / c.UNIT
        assert abs(3 * s * q / (19 * 72 * pi) - residual) < 2e-12
    assert record["eta_L2_times_residual"]["matched"] == 0
    e = 104 * 1.0001e-6
    for err in (-e, e):
        assert 1.619 < (changes["290"] + err) / (changes["480"] - err) < 1.639
    for k2, k3, cap in [
        (2 / sqrt(3), c.END[0], 2.557),
        (1 / (2 * sqrt(3)), c.END[1], 15.543),
    ]:
        assert 1 / k3 + (5 / 9 + 19 / 27) + 4 * (k2 / k3 - 1) < cap


def direct(f, lapse):
    """Geodesics in area radius, using the exact finite metric before differencing."""

    def travel(x, b):
        q = b * lapse(x) / x
        return 1 / (lapse(x) * sqrt(f(x) * (1 - q * q)))

    def bearing(x):
        q = lapse(x) / x
        return q / (x * sqrt(f(x) * (1 - q * q)))

    phi = quad(bearing, 2, 3)[0]
    return np.array(
        [
            quad(travel, 2, 3, args=(0,))[0],
            quad(travel, 2, 3, args=(1,))[0],
            phi,
            phi + asin(lapse(3) / 3) - pi / 6,
        ]
    )


def test_equal_radial_echo_and_opposite_bends():
    records = json.loads(c.OUT.read_bytes())["synthetic_per_mu"]
    h = 1e-5
    for d in (-30, 30):
        # Independent optical transfer. Same radial time element on the entire
        # interval, at finite displacement too. Only m's shell average is fixed.
        def trial(e):
            def f(x):
                return 1 - 2 * e * (1 / x + d * c.perturb(x))

            def lapse(x):
                return sqrt((1 - 2 * e / x) / f(x)) * exp(-160 * e * c.perturb(x))

            assert lapse(2) == lapse(3) == 1
            for x in np.linspace(2, 3, 19):
                assert (
                    abs(
                        1 / (sqrt(f(x)) * lapse(x))
                        - exp(160 * e * c.perturb(x)) / sqrt(1 - 2 * e / x)
                    )
                    < 1e-14
                )
            return direct(f, lapse)

        assert (
            abs(0.4 * quad(lambda x: x * (1 + d * x * c.perturb(x)), 2, 3)[0] - 1)
            < 1e-13
        )
        rates = (trial(h) - trial(-h)) / (2 * h)
        result = records[str(d)]
        expected = [
            result[key] / c.UNIT for key in ("radial", "tilted", "azimuth", "bend")
        ]
        np.testing.assert_allclose(rates, expected, atol=2e-9, rtol=0)
        assert rates[3] * np.sign(d) > 0.025
    assert records["-30"]["radial"] == records["30"]["radial"]


def test_vacuum_and_frozen_clocks():
    for frozen in (False, True):

        def n(x):
            return 0 if frozen else 0.5 - 1 / x

        def t(x):
            return log(x / 2) if frozen else 2 * log(x / 2) - (x - 2) / 2

        prediction = c.forecast(1, c.radial(t, n), n(3))
        gain = 1 if frozen else 2
        assert abs(prediction["bend"] - gain * (sqrt(8 / 9) - sqrt(3 / 4))) < 1e-13
        assert abs(prediction["radial"] - t(3)) < 1e-13

        def trial(e):
            def f(x):
                return 1 - 2 * e / x

            return direct(f, lambda x: 1 if frozen else sqrt(f(x) / f(2)))

        h = 1e-5
        np.testing.assert_allclose(
            (trial(h) - trial(-h)) / (2 * h),
            list(prediction.values()),
            atol=2e-9,
            rtol=0,
        )
