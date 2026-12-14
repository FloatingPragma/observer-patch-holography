"""Tensor composition on the named colour instrument and a held ray."""

import json
from math import ceil, exp, log, pi, sqrt

from scipy.integrate import quad

from . import echo_energy, patch_charge, prompt_balance


def inputs():
    patch = json.loads(patch_charge.OUT.read_bytes())
    beam = json.loads(prompt_balance.OUT.read_bytes())
    energy = json.loads(echo_energy.OUT.read_bytes())
    assert patch["source"] == energy["source"] == beam["source"]
    rates = [sum(beam["trials"][i]["pooled_A_B"]) / 2 for i in ("reference", "uniform")]
    return (*rates, beam["per_contact_scale"], patch["reference"]["pair_slope"], energy)


def test_same_first_variation_but_different_zero():
    c, d, gain, s, energy = inputs()
    lam = gain / c
    assert abs(3 * lam / (8 * c) - s) < 1e-13
    assert 9 * lam / 2 < 1.38 < 2
    inverse, product = 2 * gain / c, -2 * lam * log(c)
    assert abs(inverse - 0.613011) < 1e-6
    assert abs(product - 0.959757) < 1e-6
    assert 0.638 < inverse / product < 0.64
    e = energy["nominal_action_per_count"]
    assert abs(pi * e / inverse - 0.674729) < 1e-6
    assert abs(pi * e / product - 0.430960) < 1e-6
    # Second flat reference with radius ratio 1.10. Allow independent
    # errors of .0003 in each pooled contrast.
    assert (c - 0.0003) / 1.21 - (c + 0.0003) ** 1.21 - 0.0006 > 0.021
    for x in (c, d):
        b = gain * (1 / x**2 - 2 / x)
        assert abs(gain / x**2 + b - 2 * (gain / x + b)) < 1e-13
        assert gain / x**3 + b - 3 * (gain / x + b) > 2
        assert abs(-lam * log(x**3) + 3 * lam * log(x)) < 1e-13


def test_sine_point_eight_can_pass():
    c, d, gain, _, energy = inputs()
    assert energy["held_bearing_test"]["price_upper_if_direct_arrival"] < 0.12574
    assert energy["price_lower_if_proper_energy"] > 0.1304
    p = -2 * gain / c * log(d)
    i = (log(c) / log(d)) ** 1.5
    delta = 31 * (i - 1) / 3
    y = 1 / (1 + delta)
    z = exp((y**-2 - 1) / 8192)
    assert 1 < z < 129 / 128
    h = 1 - y * y
    assert 1 < 1.5 * h < 2
    assert 0.859 < 1.5 * sqrt(3) * h * y < 0.860
    # Calibrate from the integrated proper source. Bound both time integrals.
    factor = 2 * p / (pi * energy["nominal_action_per_count"])
    low = 1 - y + y * delta**2 / 114
    high = 1 - y + delta**2 / 114
    mean = 1 + delta / 29
    for rate, left, right in [(1, i ** (1 / 3), i ** (1 / 3)), (z, mean, z * mean)]:
        assert 2.735 < factor * low * left <= factor * high * right < 2.811
        for flight in (2.735, 2.811):
            leg = flight / 4
            assert 130 * (rate - 1) < 0.165 < 1 - leg
            assert [ceil((s + 1.165 + leg) / rate) for s in (0, 4, 6)] == [2, 6, 8]
            sends = (0, 63, 64, 65, 66, 128, 2, 3, 4)
            assert [ceil((s + 2 - s % 2) * rate + leg) for s in sends] == [
                3,
                65,
                67,
                67,
                69,
                131,
                5,
                5,
                7,
            ]
            assert 1 < 4 * rate - 3 * leg < 2

    long_rate = exp((y**-2 - 1) / (2 * 2**25))
    assert (2**20 + 2) * (long_rate - 1) < 0.087
    assert 1 < long_rate < z
    assert (2**20 + 2) * (z - 1) > 1
    for leg in [2.735 / 4, 2.811 / 4]:
        assert 1 < 4 * long_rate - 3 * leg < 2
        for n in [0, 128, 2**14, 2**20]:
            assert ceil((n + 2) * long_rate + leg) == n + 3

    # Check source normalization independently from the radial rest integral.
    def integrated(x):
        u = 1 + delta * x**28
        return (u - 1 / u) / 2 + 28 * (u - 1) / u**2

    assert low < quad(integrated, 0, 1)[0] < high
