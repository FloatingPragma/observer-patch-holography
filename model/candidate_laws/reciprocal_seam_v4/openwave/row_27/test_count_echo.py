"""Check the interval gates and two untagged observer 0 controls."""

import json
from math import cosh, tanh

from flint import arb, ctx
import numpy as np
from scipy.integrate import quad

from . import count_echo as c


def test_measures_and_unequal_rounds():
    # Integrate spatial shells times their allowed time width, in units R=1.
    for x in (c.DISTANCE - c.ERROR, c.DISTANCE, c.DISTANCE + c.ERROR, 2 * c.DISTANCE):
        direct = quad(lambda u: 3 * (x - u) * tanh(u) ** 2 / cosh(u) ** 2, 0, x)[0]
        assert abs(direct - c.volume(x)) < 1e-14
    assert c.ratio(2**4, 3**4, 5**4) == 1
    # Timelike legs (5,+3), (5,-3) in flat units give lengths 4,4 and 10.
    assert c.ratio(4**4, 4**4, 10**4) == 1.25
    assert c.gates(0.15)["static"][1] < c.gates(0.15)["inertial_flat"][0]
    assert c.gates(0.16)["static"][1] > c.gates(0.16)["inertial_flat"][0]


def test_endpoint_enclosures():
    with ctx.workprec(128):

        def u(x):
            return x.cosh().log() - x.tanh() ** 2 / 2

        def slope(x):
            return x.tanh() ** 3 / (4 * u(x))

        def j(x):
            return (u(2 * x) / (16 * u(x))).sqrt().sqrt()

        lo, hi = (arb(2).log() + arb(k) / 50 for k in (-1, 1))
        assert slope(2 * lo) < arb("0.494") and slope(hi) / 2 > arb("0.603")
        assert j(hi) > arb("0.8472077") and j(lo) < arb("0.8577530")
        gain = (arb(115) / 85).sqrt().sqrt()
        assert j(lo) * gain < arb("0.925086") < arb("0.927214") < 1 / gain


def test_unlabelled_controls():
    receipt = json.loads(c.OUT.read_bytes())
    assert c.report() == receipt
    assert receipt["measured_prompt_trips"] is None
    prefix = np.cumsum(c.archive.shells(2582))
    lo, hi = c.gates(0.05)["static"]
    for row in receipt["observer_0_untagged_controls"]:
        a, b, d = row["clock"]
        for dt, n in zip((b - a, d - b, d - a), row["inclusive_counts"], strict=True):
            assert n == sum(prefix[min(k, dt - k)] for k in range(dt + 1))
        assert lo < row["ratio"] < hi
        assert abs(row["ratio"] - receipt["cubic_equal_steps"]) < 0.001
