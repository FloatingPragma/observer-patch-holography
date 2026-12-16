"""Check passive traces, an unread interrogation and causal delay controls."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import expm

from . import pulse_delay as pd


def test_independent_emission_and_current():
    m = pd.m
    saved = json.loads(pd.OUT.read_bytes())
    assert json.loads(json.dumps(pd.report(), default=str)) == saved
    s, x, y = m.guide()
    a, b = [expm(-1j * s._generator(row)) for row in s.layers]
    edge = s.edges.index(m.E[5:7])
    assert edge in s.layers[1]
    currents = []
    for phase in [1.0, 1j]:
        v = ((x == 8) + phase * (x == 9)) * np.isin(y, [2, 3]) / np.sqrt(2)
        records = pd.profiles(phase)
        for t in range(1, 7):
            v = (a if t % 2 == 0 else b) @ v
            for j, r in zip(pd.SLOTS, records, strict=True):
                assert abs(np.linalg.norm(v[y == j]) ** 2 - r[t - 1]) < 2e-14
            if t == 4:
                left = np.flatnonzero(y == 5)
                right = s.swaps[edge, left]
                current = np.vdot(v[left], v[right]).imag
                currents.append(current)
                assert abs(current - (records[1][4] - F(87, 256))) < 2e-14
        assert [r[4] for r in pd.profiles(phase, True)] == [F(87, 256)] * 2
    assert abs(currents[1] - currents[0] - F(3, 256)) < 2e-14


def test_delay_and_precision():
    a, b = pd.profiles(1.0), pd.profiles(1j)
    for j in (0, 1):
        assert a[j][:4] == b[j][:4]
        assert b[j][4] - a[j][4] == (2 * j - 1) * F(3, 256)
    for both in (a, b):
        score = pd.compare(both, pd.delayed(both))
        assert score["cross_lag_two"] == 0
        for u, v in zip(
            pd.normalized(both), pd.normalized(pd.delayed(both)), strict=True
        ):
            assert v[1] - u[1] == F(1, 3)
    x = pd.compare(a, b)
    assert x["near_forward"] == -F(3, 64)
    assert x["near_reverse"] == -F(1, 128)
    assert x["cross_lag_two"] == F(3, 32)
    eps, delta = 1e-6, 0.001
    high = max(max(v) for data in (a, b) for v in pd.normalized(data))
    assert (1 + high) * eps / (pd.m.edge_rate() / 8 - eps) < delta
    v = pd.normalized(b)[0]
    assert all(v[j + 1] - v[j] / 4 > 1.25 * delta for j in range(3))
    assert 2.5 * delta < 1 / 128 and 6 * delta + 2 * delta**2 < 3 / 32
