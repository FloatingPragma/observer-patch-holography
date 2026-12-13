"""Check the collective beat and all state-independent local price assignments."""

import json
from pathlib import Path

import numpy as np

from . import relative_clock as c


DATA = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
ERR = 1e-5


def rates(k):
    return np.asarray(DATA[k]) / DATA["unit"]


def overlap(k):
    a, b = (2 * rates(k) - 1).T
    return a - 1j * b


def test_balanced_clocks():
    c.verify(c.read(), DATA)
    assert DATA["unit"] == 10**9 and DATA["indices"] == [916, 1179]
    assert DATA["holders"][2:4] == [1557804672, 1557804864]
    signal = overlap("cycle")
    angle = -np.angle(signal)
    e = np.sqrt(8) * ERR
    assert (
        abs(abs(signal) - 1) < 2e-9
        and 0.23325 < angle - np.arcsin(e) < angle + np.arcsin(e) < 0.23332
    )
    r = overlap("steps")
    for direct in (1, -1):
        z = r if direct == 1 else r.conjugate()
        q = (direct * angle + 2 * np.pi * np.arange(4)) / 4
        ports = (1 + (z[:, None] * np.exp(1j * q)).real) / 2
        assert np.min(ports[:, 0, None] - ports[:, 1:]) > 0.176 + e + np.arcsin(e) / 4
    assert 4 * 172 / 108 + 9 * np.pi / 2 < 8 * np.pi - 0.234


def contrast():
    terms = np.vstack((rates("cuts").reshape(-1, 2) / 3, rates("odds") * np.pi / 2))
    steady = json.loads(Path(c.p.__file__).with_suffix(".json").read_bytes())
    assert (
        np.max(
            abs(terms.sum(0) - 32 * np.asarray(steady["duration"][:2]) / steady["unit"])
        )
        < 3e-8
    )
    return terms[:, 0] - terms[:, 1]


def test_signed_assignments():
    d = contrast()
    err = 2 * ERR * (36 / 3 + 9 * np.pi / 2)
    assert abs(d.sum() + 0.06210544) < 1e-7
    assert np.sum(abs(d)) + err < 0.219
    assert (
        np.maximum(0, d).sum() + err < 0.079 and np.minimum(0, d).sum() - err > -0.141
    )
    assert np.sum(d.reshape(5, 9)[:, 1:8]) - err > 0.0279


def test_prediction():
    a, b, x, y = rates("initial")
    mean = (a + b) / 2
    n = DATA["hold"]
    assert n == 6

    def predict(d):
        return mean + (x - mean) * np.cos(n * d) + (y - mean) * np.sin(n * d)

    actual = rates("later")
    assert abs(predict(-np.angle(overlap("cycle"))) - actual[2]) < 1e-8
    assert abs(actual[:2].mean() - mean) < 2e-9
    assert 5 * ERR + n * np.arcsin(np.sqrt(8) * ERR) / 2 < 0.00014
    assert actual[2] - ERR > 0.2843 and mean + ERR < 0.2195
    # All apportioned prices have their maximum forecast at the positive endpoint.
    for lo, hi, bound in ((-0.141, 0.079, 0.2381), (-0.219, 0.219, 0.282)):
        assert y - mean > 0 and n * max(abs(lo), hi) < np.pi / 2
        assert (y - mean) * np.cos(n * lo) > abs(x - mean)
        assert predict(hi) + 4 * ERR < bound
    assert abs(predict(contrast().sum()) - 0.18126627) < 1e-7
