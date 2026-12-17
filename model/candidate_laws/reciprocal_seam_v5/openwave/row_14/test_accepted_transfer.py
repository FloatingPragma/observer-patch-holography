"""Transfer from a parity-passing ensemble, with independent line calibration."""

import json
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

import numpy as np

from . import uniform as u

HERE = Path(__file__).parent
S = json.loads((HERE / "selector.json").read_bytes())
B = json.loads((HERE / "bridge.json").read_bytes())


def test_accepted_switch():
    assert S["homes"] == B["homes"] and S["manifest"] == B["manifest"]
    unit = S["unit"]
    assert unit == B["unit"] == 10**8
    assert S["width"] == u.WIDTH and S["draws"] == u.DRAWS
    delay = F("0.000121")
    assert u.cost_error() < delay
    rounding = F(1, unit)
    err = F("0.0001") + rounding
    h = F(".502")
    assert (F(B["switch"][0], unit) + err) / (F(B["pair"][0], unit) - err) < h
    assert F("1.415") ** 2 > 2
    direct = F(".000111")
    assert (F(B["fringe"], unit) + F("1.415") * err) ** 2 / (1 - h) < direct

    for j, (source, dest, w, f, floor) in enumerate(
        [
            ("N", "P", F(".01356"), F(".017"), F("3.968")),
            ("P", "N", F(".01916"), F(".016"), F("3.503")),
        ]
    ):
        top, runner = (F(v, unit) for v in S[source]["at_stop"]["17"])
        accept = F(S[source]["minimum_loss"], unit)
        assert top - runner > 2 * rounding
        assert (top - accept + delay + rounding) / (top - runner - 2 * rounding) < w
        switch = F(B["switch"][j], unit) - err
        pair = F(B["pair"][1 - j], unit) + err
        assert (1 - w) * switch - h * delay > F(".034")
        assert pair > f and direct < f * switch
        # One linear witness for numerator and denominator, with all misses.
        assert (1 - w) * (direct - f * switch) + h * (w * (pair - f) + delay * pair) < 0
        d0 = F(S[dest]["target"][0], unit)
        d1 = F(S[dest]["next_price"], unit)
        assert d1 > d0
        lower = d1 - f * (d1 - d0) - F(".0011") - rounding
        assert lower > floor
        # The destination selector ceiling already includes its own delay.
        assert S["columns"][0] == "price"
        gap = lower - F(S[dest]["upper"][0], unit)
        assert gap > (F(".9400"), F(".2158"))[j]
        assert 25 * delay < F(".0031")
        # Eight odd probabilities and 4 x 9 squared-cut means divided by 36.
        assert 8 * F(22, 14) + 36 * F(36, 108) < 25
        observed = gap - F(".0031") - 2 * 25 * F(".00004")
        assert observed > (F(".9349"), F(".2107"))[j]


def test_weight_cap_without_delay_can_fail():
    """Prepare coherent contaminants on the actual path, without requiring selector passage."""
    profile = json.loads((HERE / "profile.json").read_bytes())
    g = u.profile.source.guide(False)
    a, b, c, _ = (g.layer(k) for k in u.split_cost.LAYERS)
    active = g.layer((4, 8, 0))
    cuts = np.repeat(g.data[3][:, 8], 5)

    def line(label, held):
        phase = profile[label]["duration_and_phase"][1]
        ref = {"unit": profile["unit"], label: {"phase": phase}}
        return u.profile.line(g, ref, label, held)[0]

    lines = [line("N", 4), line("P", 5)]
    for j, (weight, cap) in enumerate(((0.013, 0.017), (0.019, 0.016))):
        origin, dest = [0, 3] if j == 0 else [3, 0]
        target = c @ (b @ (a @ lines[1 - j]))
        # Pull the opposite target back through the switched branch only.
        pull = b.conj().T @ (active.conj().T @ target)
        pull = a.conj().T @ pull
        pull[cuts != origin] = 0
        x = lines[j]
        pull *= np.exp(-1j * np.angle(np.vdot(x, pull)))
        orth = pull - x * np.vdot(x, pull)
        orth /= np.linalg.norm(orth)
        trial = sqrt(1 - weight) * x + sqrt(weight) * orth
        assert abs(1 - abs(np.vdot(x, trial)) ** 2 - weight) < 1e-10
        switched = active @ (b @ (a @ trial))
        switched[cuts != dest] = 0
        prob = abs(np.vdot(target, switched)) ** 2 / np.linalg.norm(switched) ** 2
        assert prob > cap + 0.005
