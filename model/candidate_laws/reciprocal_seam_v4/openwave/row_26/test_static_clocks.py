"""Independent pressure, flat-timing and optical checks."""

from fractions import Fraction as F
import json
from math import acos, ceil, cos, pi, sin, sqrt

import numpy as np
from scipy.optimize import brentq

from . import static_clocks as m
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_calibration_and_pressure():
    check(m.read(), DATA)
    s = m.volume.c.prepare()[0]
    assert abs(10 * s / pi**2 - DATA["nominal_radius_ticks"]) < 1e-9
    # Twice-boosted signals cancel the flux. A zero-pressure medium fails.
    for pressure, target in [(F(-1, 3), F(59, 27)), (0, F(25, 9))]:
        assert (F(5, 3) ** 2 + F(4, 3) ** 2 * pressure) == target
    assert DATA["measured_physical_delay"] is DATA["measured_bearing"] is None


def test_timing_bound_and_unsampled_wait():
    for L in [F(".554"), F(".55734"), F(".561")]:
        for eps in [L / 2, F(".00001")]:
            test = m.control(L, eps)
            assert test["drift"] == "0"
            for t in test["triples"]:
                assert all(ceil(F(u)) == 5 for u in t["arrivals"])
                assert F(t["mean_wait"]) > F("3.065")
                assert F(t["mean_wait"]) - eps / 3 == 4 - 5 * L / 3


def test_embedding():
    # Follow a unit-speed great circle to its other intersection with the rim.
    L = DATA["nominal_radius_ticks"]
    for name, row in DATA["nominal"].items():
        K = row["K"]
        angle = brentq(lambda t: 1.5 * (t - sin(t) * cos(t)) - K**1.5, 0, pi / 2)
        c = 0.79
        start = np.array([cos(angle), sin(angle), 0])
        vel = np.array([c * sin(angle), -c * cos(angle), sqrt(1 - c * c)])

        def ray(t):
            return cos(t) * start + sin(t) * vel

        end = brentq(lambda t: ray(t)[0] - start[0], 0.01, pi)
        echo = 2 * L * end / sqrt(K)
        sweep = acos(ray(end)[1] / sin(angle))
        assert abs(echo - row["echo_ticks"]) < 1e-11
        assert abs(sweep - row["central_angle"]) < 1e-11
        assert ceil(echo) == (3 if name == "zero" else 2)
        assert (sweep > 2.17) == (name == "zero")
