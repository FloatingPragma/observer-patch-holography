"""Controls with a relayed light signal in two distinct reference metrics."""

from fractions import Fraction as F
import json
from math import tanh, cosh, log
import numpy as np
import pytest
from . import conformal_echo as c


def test_without_a_shared_epoch_or_unit():
    assert c.ratio([11, 15, 19, 23]) == 4
    for x in [F(1, 7), F(1, 4), F(2), F(19, 3)]:
        for d in [F(3, 2), F(4), F(7, 4)]:
            times = c.flat(x, d)
            assert c.ratio([5 * y + 9 for y in times]) == (1 + d) ** 2 / d
            for n, time in enumerate(times):
                assert abs(float(time) - tanh((log(x) + n * log(d)) / 2)) < 1e-14
    a, b, h, j = c.flat(F(1, 4), 4)
    assert b - a == h - b and h - b != j - h
    with pytest.raises(ValueError):
        c.ratio([0, 1, 1, 2])


def test_matched_conformal_data():
    obs = json.loads(c.OUT.read_bytes())
    assert obs["measured_echo_times"] is None
    r = c.report()
    assert r["source_sha256"] == obs["source_sha256"]
    assert r["settings"] == obs["settings"] and len(r["settings"]) == 21
    for x in r["settings"].values():
        a, b, t, z, w = x["setting"]
        norm = a * a + b * b + (z - w) ** 2
        assert t == 0 and abs(x["field"] * (1 + norm) - 1) < 1e-9
        assert abs(norm - 2 * z * w * (x["collision"] - 1)) < 1e-9
    s, f = c.gates(log(2))
    assert s[1] < 4.89 < 4.99 < f[0]
    assert c.gates(log(2), tol=0.1)[0][1] > c.gates(log(2), tol=0.1)[1][0]


def test_interval_rule():
    # The determinant before and after a fractional linear change of clock.
    for d in (0.1, log(2), 1.2):
        t = np.array([tanh(1.3 + i * d) for i in range(4)])
        assert abs(c.ratio(t) - 4 * cosh(d) ** 2) < 1.0e-9
