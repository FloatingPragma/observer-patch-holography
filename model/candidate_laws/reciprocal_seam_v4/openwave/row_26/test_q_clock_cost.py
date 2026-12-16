"""Response signs, general work transfer and attaining scalar examples."""

import json
from fractions import Fraction as F
from math import acos, pi, sin

import numpy as np
import pytest

from . import q_clock_cost as q


def test_replay_and_third_prediction():
    data = q.report()
    saved = json.loads(q.OUT.read_bytes())
    for label, values in data.pop("detunings").items():
        assert saved["detunings"][label] == pytest.approx(values, rel=0, abs=1e-14)
    saved.pop("detunings")
    assert saved == json.loads(json.dumps(data, default=str))
    assert data["lag"] == [9, F(35, 3), F(175, 27)]
    assert data["excess"] == F(29, 81)
    assert data["two"]["node"] == F(19, 27)
    assert data["three"]["node"] == F(130, 171)
    assert data["three"]["share"] == F(361, 390)
    assert data["nominal"]["extra_half_difference"] > F(154, 10000)
    assert data["error_0.001"]["extra_half_difference"] > F(1184, 100000)


def test_incidence_and_conserved_cost_beyond_scalar_prices():
    # Independent paired copies with distinct equal-frequency directions.
    # Test a quadratic with a skew coupling, not a scalar function of D.
    k = np.diag([0.5, 0.5, 0.0])
    u = np.array([1.0, -1.0, 2.0, 0.0, 0.0, 0.0])
    eye = np.eye(3)
    t = np.block([[eye - k.T @ k, k.T], [-k, eye]])
    pulse = np.r_[np.zeros(3), -54 * k @ u[:3]]
    gain = np.r_[18 * k.T @ k @ u[:3], np.zeros(3)]
    np.testing.assert_allclose(
        18 * (2 * u - t @ u - np.linalg.solve(t, u)), gain, atol=1e-13
    )
    a = np.diag([2.0, 2.0, 3.0])
    skew = np.array([[0, 0.3, 0], [-0.3, 0, 0], [0, 0, 0]])
    m = -a @ k.T / 2 + skew
    energy = np.block([[a, m], [m.T, a]])
    np.testing.assert_allclose(t.T @ energy @ t, energy, atol=1e-13)
    assert min(np.linalg.eigvalsh(energy)) > 0

    def quadratic(v):
        return v @ energy @ v

    start = np.arange(6)
    delta = (
        quadratic(start + gain + 4 * u)
        - quadratic(start + gain)
        - quadratic(start + 4 * u)
        + quadratic(start)
    ) / 2
    assert 2 * quadratic(pulse) == pytest.approx(81 * delta, rel=1e-14)
    # An unpaid mixed term is a different observable.
    assert 2 * quadratic(pulse) != pytest.approx(81 * (delta + 0.02), rel=1e-14)


def test_local_field_recurrence():
    p, _, s, _ = q.q_shape.q.apparatus()
    g = p.chart
    # Turn the incident magnetic pair, with unit electric phase.
    e = s.edges[1]
    initial = [F()] * len(g.area)
    for edge, sign in ((e, -1), (e[::-1], 1)):
        i = g.index[edge]
        initial[i] = sign * F(6, g.area[i])
    from collections import defaultdict

    state = defaultdict(F), initial
    k = []
    for _ in range(3):
        state = q.q_shape.q.fb.step(g, state)
        k.append(-state[0][e])
    assert k == [9, F(35, 3), F(175, 27)]


def test_single_oscillator_minimum_and_limit_of_two_positive_lines():
    k = np.array([9, 35 / 3, 175 / 27])
    t = acos(1 - 19 / 54)
    w = 9 / sin(t)
    np.testing.assert_allclose(
        [w * sin(i * t) for i in (1, 2)], k[:2], rtol=0, atol=5e-14
    )
    assert w * sin(3 * t) == pytest.approx(496 / 81)
    assert w * t == pytest.approx(10.230689416226, abs=1e-12)
    mean = 19 / 27
    for low in (0.1, 0.01, 1e-5, 1e-9):
        high = mean + (29 / 729) / (mean - low)
        p = (mean - low) / (high - low)
        omega = np.arccos(1 - np.array([low, high]) / 2)
        weight = 9 * np.array([1 - p, p]) / np.sin(omega)
        assert min(weight) > 0
        np.testing.assert_allclose(
            [weight @ np.sin(i * omega) for i in (1, 2, 3)], k, rtol=0, atol=3e-14
        )
        assert weight @ omega > 10.247538062920
    assert weight @ omega == pytest.approx(10.247538062920, abs=1e-10, rel=0)


def test_envelopes_under_aliases_and_reading_errors():
    k = [9, F(35, 3), F(175, 27)]
    omega = np.linspace(0, 8 * pi, 3001)
    for degree in [1, 2]:
        data = q.bounds(k, degree)
        a, b, c = map(float, data["lag_weights"])
        assert (
            np.max(
                a * np.sin(omega)
                + b * np.sin(2 * omega)
                + c * np.sin(3 * omega)
                - omega
            )
            < 1e-13
        )
        x, y = data["minimum"]
        assert x < y < x + F(1, 10**13)
    with pytest.raises(ValueError):
        q.bounds([1, 2, 3], 1)
    with pytest.raises(ValueError):
        q.bounds([1, 0, 0], 1)
    with pytest.raises(ValueError):
        q.cost_budget(q.bounds(k, 2), F(1, 10))
