"""Check the timer by the public first-service records and a separate analytic calculation."""

import json
from math import atan, cos, log, pi, sin, sqrt, tan
import os
from pathlib import Path

import numpy as np
import pytest

from . import duration as d


def test_replay():
    assert d.experiment() == json.loads(d.OUTPUT.read_bytes())


def test_independent_gate():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT for the second implementation of the joint clock")
    assert d.experiment(Path(root)) == json.loads(d.OUTPUT.read_bytes())


def test_terminal_answers():
    # The clock compares charged 1 with neutral 4 with link values 0 or -1.
    g, shift = pi/4, 1/216
    w = sqrt(g*g + shift*shift)
    l = (g*sin(w)/w)**2
    phi = 2*atan(shift*tan(w)/w)

    def transfer(count):
        assert 0 < phi + count/108 < pi
        return 4*l*(1-l) * cos((phi + count/108)/2)**2

    expected = dict(pulse=l, zero=transfer(0), hit=0.5, first=transfer(1),
                    yes=0.5*transfer(1), copied=2*l*(1-l))
    for k, count in (("open", 0), ("parallel", 1), ("both", 2), ("reverse", 2), ("padded", 6)):
        expected[k] = [transfer(count)] * 3
    for name, result in d.predictions().items():
        np.testing.assert_allclose(result, expected[name], rtol=0, atol=1e-12)


def test_duration_bound():
    receipt = json.loads(d.OUTPUT.read_bytes())
    first, report, controls, bound = d.read(receipt)
    assert first[0] < 1/108 < first[1]
    assert np.all(report[:, 0] < 2/108) and np.all(report[:, 1] > 2/108)
    for k, count in (("parallel", 1), ("reverse", 2), ("padded", 6)):
        assert np.all(controls[k][:, 0] < count/108)
        assert np.all(controls[k][:, 1] > count/108)
    assert bound < 1.414 < pi**2 / log(2)
    raw = receipt["counts"]
    assert abs(sum(raw["service"][:2])/d.N - 0.5) <= d.ERROR
    assert raw["copied"]/d.N < 0.51
    for k in raw["open"]:
        assert abs(k-raw["zero"]) < 2*d.N*d.ERROR
    # Mean use of the clock. Ask D again on either sharp seat after a miss.
    # With a reset, two whole additional turns restore D before each retry.
    fresh = d.probe.pulse((0,))
    for i in [0, 1]:
        a = np.eye(16)[:, 2*i]
        assert abs(np.linalg.norm((fresh @ a)[:2])**2 - 0.5) < 1e-12
        assert abs(np.linalg.norm((fresh @ fresh @ a)[2-2*i:4-2*i])**2 - 1) < 1e-12
    for mean in (2, 4):
        assert log(2) * max(report[:, 1]) / (mean*first[0]) < 1.414 / mean
    phase, direct, reset = d.including_delivery(receipt)
    assert phase[0] < 56/108 < phase[1]
    assert reset[1] < 9.85 < pi**2 / log(2) < 19.13 < direct[0]
