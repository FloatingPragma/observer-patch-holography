"""Read cell charge probabilities, pitch and half power independently."""

import json
from itertools import pairwise
from math import cos, sqrt
from pathlib import Path

import numpy as np

from ...runner import check
from . import cell_probe as c

SAVED = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_circulations_and_arm_identity():
    check(c.read(), SAVED)
    links = c.e.waves.wiring(False)
    for (left, right), path in zip(c.e.INTER, SAVED["returns"], strict=True):
        assert (path[0], path[-1]) == (right, left)
        for a, b in pairwise(path):
            assert links[a, b] == links[b, a] > 0
            assert (a, b) not in c.e.EDGES and (b, a) not in c.e.EDGES
    for panel in SAVED["panels"]:
        s, ix, _, _ = c.e.guide(links, panel["f"])
        a, _ = c.e.end.neutral.layers(s, ix)
        for j, receipt in enumerate(panel["calibration"]):
            for sign, rates in zip((1, -1), receipt["plus_minus"], strict=True):
                kick = [sign * (int(i + 1 == j) - int(i == j)) for i in range(4)]
                arm = c.e.pulse(s, ix, kick)
                scalar = (2 * rates[0] - 1) + 1j * (2 * rates[1] - 1)
                expect = scalar * a * np.exp(-1j * sign * (c.e.CELLS == j) / 18)
                np.testing.assert_allclose(arm, expect, atol=1e-13, rtol=0)


def test_profiles_and_falsifiers():
    panels = SAVED["panels"]
    for panel in panels:
        p = np.array(panel["profiles"])
        np.testing.assert_allclose(p[1:3], np.stack([p[0]] * 2), atol=1e-13, rtol=0)
        assert panel["delay_odd"][0] < 1e-25
        assert panel["delay_odd"][1] > 0.16
        marked = (1 - (p**2).sum(axis=1)) * c.PASS / 2
        np.testing.assert_allclose(panel["marked_joint"], marked, atol=1e-15, rtol=0)
        for row in panel["observations"]:
            obs = np.array(row["pass_joint"])
            forecast = abs(p @ np.exp(-1j * row["k"] * np.arange(5))) ** 2
            np.testing.assert_allclose(obs[:, 0], c.PASS, atol=1e-15, rtol=0)
            np.testing.assert_allclose(
                1 - 2 * obs[:, 1] / obs[:, 0], forecast, atol=1e-12, rtol=0
            )
            assert obs[4, 1] < 1e-25
            assert abs(1 - 4 * obs[5, 1] / obs[5, 0] - cos(row["k"])) < 1e-12
    np.testing.assert_allclose(
        panels[0]["profiles"][0], panels[1]["profiles"][0][::-1], atol=1e-13, rtol=0
    )
    low, high = panels[0]["observations"][1:3]
    assert low["uncorrected"][0] > 9 * c.PASS and high["uncorrected"][0] < 6 * c.PASS
    assert low["pass_joint"][3][1] > 4e-5
    assert panels[2]["observations"][1]["pass_joint"][0][1] > 5.9e-5


def test_half_power_without_inserting_pulse_strength():
    panel = SAVED["panels"][0]
    p = np.array(panel["profiles"][0])
    corr = np.array([p[:-d] @ p[d:] for d in range(1, 5)])
    assert corr[0] - 3 * corr[2] - 16 * corr[3] > 0.034
    assert 2 * corr @ np.arange(1, 5) ** 2 < 1.24
    eps = 1e-7
    err = 4 * sqrt(2) * eps
    total = 1.2e-7
    assert eps + err * (2 * sqrt(c.PASS) + err) < total
    dz = 6 * total / (c.PASS - total)
    assert dz < 0.006 and 1.24 * dz + (2 + 5 * eps) * 5 * eps < 0.0075
    for sign, row in zip((1, -1, 1, -1), panel["observations"][1:], strict=True):
        (rate, joint), (pair, odd) = np.array(row["pass_joint"])[[0, 5]]
        z = 1 - 4 * odd / pair
        assert dz < z < 1 - dz
        q = np.polynomial.chebyshev.chebval(z, np.r_[p @ p, 2 * corr])
        assert abs(q - (1 - 2 * joint / rate)) < 1e-12
        assert sign * (q - 0.5) > 0.0184
        assert sign * (rate / 4 - joint) > 1.13e-6 > total * 1.25
