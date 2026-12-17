"""Independent metric and clock checks for the held radius."""

import json
from math import sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.journey.test_readings import assert_same
from . import exterior as e


def test_two_clocks():
    assert_same(e.run(), json.loads(Path(e.__file__).with_suffix(".json").read_text()))
    rng = np.random.default_rng(e.SEED)
    # An explicit renewal loop independent of the vectorized counter.
    z = rng.random((4000, 2)) < 0.875
    f = rng.random(z.shape) < 0.5
    balance = observed = 0
    for (x, y), (left, right) in zip(z, f, strict=True):
        balance += int(left) - int(right)
        if x != y or balance == 0:
            observed += 1
            balance = 0
    assert observed == e.clock.ticks(z, f)[0]


def test_vacuum_matching():
    q = float(e.Q)
    R, s = sqrt(q) * float(e.INNER), sqrt(q) * float(e.OUTER)
    beta = 1 - R**2 / q
    for k in (0, 0.75, 1.8, 2, 2.5):
        mass = R**3 * (1 / q - k) / 2
        assert abs(1 - 2 * mass / R - k * R**2 - beta) < 1e-14
        predicted = (1 - 2 * mass / s - k * s**2) / beta
        assert abs(e.mu(predicted) - mass) < 1e-14
        # Independent junction gradient test. No freedom for a mass if
        # one continues the same static lapse with a smooth first derivative.
        jump = 2 * mass / R**2 - 2 * k * R + 2 * R / q
        assert abs(jump - 6 * mass / R**2) < 1e-14
    assert abs(e.mu(58 / 49) - 0.14915533665654) < 1e-13
    assert abs(e.mu(15 / 28)) < 1e-14
