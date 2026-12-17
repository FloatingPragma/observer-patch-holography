"""Exact moment and minimum checks, independent local integral and blind controls."""

import json
from fractions import Fraction as F
from math import asin, cos, sin, sqrt

import numpy as np
from scipy.integrate import quad

from . import local_entropy as e

Q = e.quantum
DATA = json.loads((e.HERE / "local_entropy.json").read_text())


def test_receipt_and_blind_classification():
    assert DATA == e.run()
    keep = F(DATA["clock"]["ticket"])
    for arm in ("rest", "source_XY"):
        for trial in DATA[arm]:
            expected = trial["after_decode"]["target"]
            mixed = trial["after_decode"]["mixed"]
            for k, ratio in [("raw", 1), ("three", 1), ("two", 2 / (3 * float(keep)))]:
                value, window = trial["normalized"][k]
                assert abs(value - ratio * expected) < window
                rows = np.array(trial["public"][k])
                assert (rows.sum(axis=1) == trial["public"]["offers"]).all()
                if k == "two" and not mixed:
                    assert value + window < expected
            for comp in ("polar", "receiver_XY") if arm == "rest" else ("polar",):
                low, mean, high = trial[comp]
                assert low < expected < high and low < mean < high
                assert (high < 1) if mixed else (low > 0.9)
            val, err = trial["normalized"]["three"]
            cut = 0.5 if arm == "rest" else 1
            assert val + err < cut if mixed else val - err > cut
    for x, width in DATA["shuffle"]["normalized"].values():
        assert abs(x) < width


def test_axis_optima_and_exact_modes():
    z = np.array([Q.Z[j] for j in Q.GROUP])
    w = np.array(Q.WEIGHTS)
    m3 = e.nonconstant(3)
    kernel = (8 - 2 * z) / 7
    assert np.array_equal(m3, F(7, 8) * kernel - F(1, 4))
    assert np.array_equal(m3, (3 - z) / 4)
    assert w @ kernel == 1 and w @ m3 == F(5, 8)
    for n, gain in ((2, F(1, 288)), (3, F(1, 192)), (4, e.G4)):
        assert Q.sharp(n)[0] == gain
        for i in range(3):
            for j in range(3):
                terms = F(int(i == j), 6) - Q.XYZ[:, i].astype(object) * Q.XYZ[
                    :, j
                ] * F(1, 256)
                assert (w * e.nonconstant(n)) @ terms == gain * int(i == j)
    assert e.area(0.75) > 1 / 288 and e.area(7 / 9) < 1 / 192
    assert 1 / 192 < e.area(7 / 8) < e.G4
    assert e.G4**2 > F(32, 105 * 25) ** 2 / 5


def test_nested_and_local_volume():
    rads = np.unique(np.r_[np.arange(1001) / 1000, 2 / sqrt(5)])
    p = np.array([e.nested_four(r) for r in rads])
    assert np.min(p) >= 0 and np.max(p) <= 1 and np.min(np.diff(p, axis=0)) >= -1e-14
    np.testing.assert_allclose(
        (p[:, 0] - p[:, 1]) * float(e.G4), [e.area(r) for r in rads], rtol=0, atol=1e-16
    )
    v, w, _ = e.panel.design()
    b = np.array([0.7, -0.3, 0.4])
    f = b @ b / 6 - (v @ b) ** 2
    directions = np.vstack([np.eye(3), -np.eye(3)])

    def radial(angle):
        transfer = e.panel.transition(sin(angle) * directions, v, w)
        return 4 * cos(angle) * (transfer @ f).mean()

    for R in [0.3, 0.75, 0.9]:
        a = asin(R)
        area = 3 * cos(a) / R * quad(lambda t: sin(t) ** 2 * radial(t), 0, a)[
            0
        ] - R**2 * radial(a)
        assert abs(area - e.area(R) * (b @ b)) < 1e-14
