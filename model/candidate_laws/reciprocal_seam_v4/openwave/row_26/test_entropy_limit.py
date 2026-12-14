"""Independent numerical optimum and a control that exceeds the narrow limit."""

import json
from math import exp, pi

import numpy as np
from scipy.optimize import brentq

from . import entropy_limit as m


def test_bound_and_source():
    d = m.read()
    assert json.loads(m.OUT.read_bytes()) == d
    assert (
        d["proper_speed"] is d["proper_volume"] is d["gravitational_constant"] is None
    )
    # Independent check from the two published sign means, allowing table rounding.
    c = json.loads(m.low_inner.fb.OUT.read_bytes())
    x, y = c["xy"][2]
    slope = pi**2 * 17 / 36 * (1 - y / x)
    a, b = np.array(d["required_downward_slope"]) / m.UNIT
    assert abs((a + b) / 2 - slope) < 2e-8
    assert 250 < 1 + a * exp(1 + a) < 1 + b * exp(1 + b) < 251
    assert d["minimum_alphabet_at_unit_speed"] == 251


def test_constructed_peak_and_held_limit():
    # For each n one big cell and n-1 smaller ones attain the bound.
    # The alternative places every report in the big cell.
    for n in (108, 243, 250, 251):
        b = brentq(lambda t: t * exp(1 + t) - (n - 1), 1, 5)
        p = np.full(n, b / ((n - 1) * (1 + b)))
        p[0] = 1 / (1 + b)
        assert abs(p.sum() - 1) < 1e-14 and p.argmax() == 0
        q = np.zeros(n)
        q[0] = 1
        drop = (q - p) @ np.log(p)
        assert abs(drop - b) < 1e-12

        def h(v):
            return -v @ np.log(v)

        eps = 1e-5
        assert abs((h(p - eps * (q - p)) - h(p + eps * (q - p))) / (2 * eps) - b) < 1e-8
        if n < 251:
            assert drop < 3.3189
        else:
            assert drop > 3.319
        if n == 243:
            assert 3.29617501 < drop < 3.29617502
            # Spreading the alternative uniformly over the small cells flips the sign.
            assert (np.roll(q, 1) - p) @ np.log(p) < 0
