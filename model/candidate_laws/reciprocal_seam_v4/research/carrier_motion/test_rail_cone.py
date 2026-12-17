"""Causal segment bounds from the two orientations of the guide."""

import json
from math import sqrt

import sympy as sy

from . import rail_cone as rc


def test_range():
    d = json.loads(json.dumps(rc.make()))
    assert d == rc.read("rail_cone")
    a = 4 * sqrt((1 + 1 / sqrt(5)) / 2)
    assert 1 / a < d["max_step_upper"] < 0.293893
    assert 3.7959 < d["Q_min_step_lower"]
    assert 12.916 < d["min_clock_or_action_ratio_lower"] < a * d["Q_min_step_lower"]
    assert 2.591 < d["only_Huygens_radius_over_cN_lower"] < (7 * a - 1) / (2 * (a + 1))


def test_hits_and_control():
    r = rc.read("rail_response")
    K = rc.decode(r["commutators"][1])
    a, b = [r["links"].index(k) for k in ("AJ", "EF")]
    assert K[a, b] == K[b, a] == -3
    X, e = rc.geometry()
    u, v = X[e[a][1], :] - X[e[a][0], :], X[e[b][0], :] - X[e[a][0], :]
    t, s = sy.symbols("t s")
    w = X[e[a][0], :] + s * u - X[e[b][0], :] - t * (X[e[b][1], :] - X[e[b][0], :])
    assert sy.expand(w.dot(w) - v.dot(v) - (s - t) ** 2) == 0
    assert sum(1 for i in range(10) for j in range(i) if K[i, j]) == 28
