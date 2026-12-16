"""Test both displacements against the field update and one further AB release."""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import acos, pi, sin

import numpy as np
import pytest

from . import q_clock_cost as cost

shape = cost.q_shape


def x_apply(g, e):
    """Electric block of 2I−T−T⁻¹ at zero magnetic input. T⁻¹ keeps E here."""
    assert all(d in g.index for d, v in e.items() if v)
    forward, _ = shape.q.fb.step(g, (defaultdict(F, e), [F()] * len(g.area)))
    return shape.linear((1, e), (-1, forward))


def test_one_integer_drive_and_conjugate_impulse():
    p, h, panel, ids = shape.q.apparatus()
    g = p.chart
    ab = panel.edges[1]
    history = shape.observed(g, h, panel, ids)
    _, coeff = shape.design(g, history)
    e = history[0]
    assert e == {ab: 1, ab[::-1]: -1}
    b = cost.q_load.kick(g, defaultdict(F), [(ab, F(1))])
    # T(u−b/54) = u, with the pulse sign fixed before propagation.
    check, z = shape.q.fb.step(g, (defaultdict(F, e), [-x / 54 for x in b[1]]))
    assert shape.linear((1, check)) == e and not any(z)
    k = []
    for _ in range(3):
        b = shape.q.fb.step(g, b)
        k.append(-b[0][ab])
    assert k == list(map(F, json.loads(cost.OUT.read_text())["lag"]))
    first = x_apply(g, e)
    second = x_apply(g, first)
    gain = shape.turns(g, coeff["gain"])
    gamma = shape.turns(g, coeff["shape"])
    assert gain == shape.linear((18, first))
    drive = {
        1: -13,
        2: -1,
        3: 6,
        5: 1,
        6: 1,
        7: 2,
        8: 2,
        10: -1,
        12: -2,
        13: -1,
        14: -1,
    }
    j = shape.turns(g, drive)
    assert j == shape.linear((162, second))
    assert j == shape.linear((F(1, 3), gamma), (F(19, 3), gain))
    assert j[ab] == 19
    for i in ids:
        base, gain_row, a, joint = [
            shape.visit(h, panel, i, u) for u in ({}, gain, gamma, j)
        ]
        assert joint["hop"] > 0.419 and abs(0.5 - joint["odd"]) < 0.376
        sign = joint["change"] / 4
        assert abs(sign) == 1
        assert joint["detuning"] == pytest.approx(sign * 19 / 27, rel=0, abs=1e-14)
        assert 3 * (joint["detuning"] - base["detuning"]) == pytest.approx(
            a["detuning"] + 19 * gain_row["detuning"] - 20 * base["detuning"],
            rel=0,
            abs=2e-14,
        )


def test_calibrated_bound_and_resolution():
    k1, k2, k3 = map(F, json.loads(cost.OUT.read_text())["lag"])
    m1, m2 = 2 * k1 - k2, 5 * k1 - 4 * k2 + k3
    t = m2 / m1
    assert m1 == F(19, 3) and t == F(130, 171)
    terms = [cost.coefficient(i) * t**i for i in range(19)]
    lower = sum(terms)
    upper = lower + cost.coefficient(19) * t**19 / (1 - t / 4)
    assert F("1.14975064467183") < lower < upper < F("1.14975064467185")
    # A tangent to the positive truncated series also minorizes f.
    slope = sum(i * x for i, x in enumerate(terms)) / t
    intercept = lower - slope * t
    assert intercept > 0 and slope > 0
    gain = 3 * intercept + 10 * slope
    assert gain < F("5.251")
    assert m1 * (lower - 1) / 3 > F(".31614")
    eps = F(1, 1000)
    lag_bound = m1 * lower - 6 * eps * gain
    price_error = F(11, 14) * (1 / F(499) + (1 + F(376, 419)) / 418)
    assert price_error < F(".00515")
    assert lag_bound / 9 - F(19, 27) - price_error > F(".0967")
    assert lag_bound / (m1 + 9 * price_error) > F("1.136")


def test_principal_clock_ceilings():
    k1, k2, k3 = map(F, json.loads(cost.OUT.read_text())["lag"])
    mu = (2 * k1 - k2) / k1
    second = (5 * k1 - 4 * k2 + k3) / k1
    variance = second - mu**2
    assert k1 * variance / 6 == F(29, 486)

    def upper(x):
        return sum(cost.coefficient(i) * x**i for i in range(19)) + (
            cost.coefficient(19) * x**19 / (1 - x / 4)
        )

    for cap, limit in [(F(1), F("1.139025")), (F(4, 3), F("1.139309"))]:
        t = mu - variance / (cap - mu)
        p = variance / ((cap - mu) ** 2 + variance)
        assert 0 < t < mu < cap and 0 < p < 1
        assert (1 - p) * t + p * cap == mu
        assert (1 - p) * t**2 + p * cap**2 == second
        assert (1 - p) * upper(t) + p * upper(cap) < limit < F("1.14975")


def test_positive_lifts_approach_scale_floor():
    mu = 19 / 27
    for low in (0.1, 0.01, 0.001, 0.0001, 0.000001):
        hi = mu + (29 / 729) / (mu - low)
        omega = [acos(1 - x / 2) for x in (low, hi)]
        upper = (mu - low) / (hi - low)
        wl, wh = [
            9 * z / sin(t) for z, t in zip((1 - upper, upper), omega, strict=True)
        ]
        angle, h = omega
        scale = h / sin(h)
        lift = wl * (scale * sin(angle) - angle) / (2 * pi)
        assert 0 < lift < wl
        weights = [wl - lift, lift, wh]
        lifted = [angle, angle + 2 * pi, h]
        k = [
            sum(w * sin(j * t) for w, t in zip(weights, lifted, strict=True))
            for j in (1, 2, 3)
        ]
        np.testing.assert_allclose(k, [9, 35 / 3, 175 / 27], rtol=0, atol=1e-12)
        costs = [
            sum(
                w * t * x**j
                for w, t, x in zip(weights, lifted, (low, low, hi), strict=True)
            )
            for j in (0, 1, 2)
        ]
        np.testing.assert_allclose(
            costs, scale * np.array([9, 19 / 3, 130 / 27]), rtol=0, atol=1e-13
        )
        assert scale > 1.14975064467
    assert scale < 1.14975067
