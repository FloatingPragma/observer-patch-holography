"""Operator calibration and an independent geometric falsifier."""

import json
from math import sqrt

import numpy as np
from scipy.integrate import quad

from . import prompt_balance as m


def test_both_first_arrival_operators():
    u, v = m.c.a.layer_matrices()
    cycle, q, x, y = m.c.d.setup((u, v))
    for initial in (x, y):
        seen = np.zeros_like(q)
        for k in (4, 3, 3, 4):
            seen += k * initial / 14
            initial = cycle.conj().T @ initial @ cycle
        np.testing.assert_allclose(seen, q, rtol=0, atol=1e-14)
    # 2s slope fixed by separately calibrated odds, before any finite trial.
    s, w = m.c.prepare()
    p0 = w @ m.c.SPECTRUM
    gain = s * (1 + 3 * p0) ** 2 / 24
    assert abs(gain * 24 / (1 + 3 * p0) ** 2 - m.c.slope(p0)) < 1e-14
    assert 4 - 6 * s > 0.699


def test_pair_and_whole_calibrations():
    r = m.run()
    m.c.d.check(r, json.loads(m.OUT.read_bytes()))
    rows = r["trials"]
    control, trial = rows["coherent"], rows["uniform"]
    assert abs(rows["reference"]["indicator"] - 0.61301115) < 1e-8
    assert -0.08016 < trial["change"] < -0.08015
    assert -0.03521 < trial["residual"] < -0.03520
    assert abs(rows["same_adjacent"]["indicator"] - trial["indicator"]) < 1e-13
    assert rows["same_adjacent"]["residual"] < -0.29
    assert abs(control["residual"]) < 1e-13
    assert control["inverse_before_pooling"] - control["indicator"] > 0.00364
    assert r["independent_area_calibration"] is r["proper_volume"] is None


def test_range_falsifier():
    # Allow .0001 per rate with exact blank or an independently read blank.
    p0 = 0.223877
    for error in (0.0012, 0.0024):
        largest = (1 + 3 * p0 + error) / (1 + 3 * 4 / 13 - error)
        k = sqrt(largest)
        assert (2 * k + k ** (-2)) / 3 > 1.0048

    # Independent radial example with a regular centre and outward-rising lapse.
    def y(x):
        return sqrt(1 - 0.4 * x * x)

    ratio = quad(lambda x: 3 * x * x / y(x), 0, 1)[0]
    bound = (2 + ratio) / 3
    distance = quad(lambda x: 1 / y(x), 0, 1)[0]
    radar = quad(lambda x: 1.1 / (1 + 0.1 * x * x) / y(x), 0, 1)[0]
    assert radar > distance > bound > ratio ** (1 / 3)
    # Geometry and mass alone do not order clock rates.
    other = quad(lambda x: 0.9 / (1 - 0.1 * x * x) / y(x), 0, 1)[0]
    assert other < bound
