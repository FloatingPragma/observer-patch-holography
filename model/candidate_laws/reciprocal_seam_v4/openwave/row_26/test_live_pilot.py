"""Held signal on the Level 1 chart and independent checks of the calibration."""

import json
from fractions import Fraction as Q
from math import exp, pi, sqrt

import numpy as np

from . import live_pilot as m


def test_actual_two_shears_and_silent_receiver():
    f = m.f
    chart = f.source.sphere_chart(
        f"level1-seed{f.source.SEED}", "registered", *f.source.archive(1)
    )
    law = f.source.face_step(chart)
    s, j, h, i = (chart.index[k] for k in (f.LINK, f.HOME, m.OTHER, m.REMOTE))
    pulse = chart.circuit({0: chart.curl[0][s]})
    assert not any(chart.divergence(pulse).values())
    assert pulse[s] == 1 and pulse[h] == pulse[i] == 0

    def pair(x):
        return x[h], x[i]

    zero = [Q(0)] * chart.faces
    first, mag = f.source.advance(law, pulse, zero)
    second, _ = f.source.advance(law, first, mag)
    assert pair(first) == (0, 0)
    assert pair(second) == (-Q(1, 810), -Q(31, 1188))
    assert second[h] - Q(22, 465) * second[i] == 0

    # During first electric shear insert integrated transfer 1, end transfer 0.
    delta = [Q(int(k == s)) for k in range(len(pulse))]
    field, mag = f.source.advance(law, delta, zero)
    field[s] -= 1
    assert pair(field) == (0, 0)
    assert field[j] == -Q(2, 87)
    second, _ = f.source.advance(law, field, mag)
    assert pair(second) == (-Q(2, 135), -Q(2, 135))

    # Insert transfer only at the end. It still cannot reach these ports on write two.
    late, _ = f.source.advance(law, delta, zero)
    assert pair(late) == (0, 0)

    # The c5 symmetrized lag-one covariance from independent face modes.
    b = np.zeros((len(chart.seams), chart.faces))
    for col, edges in enumerate(chart.curl):
        for row, value in edges.items():
            b[row, col] = value / sqrt(chart.areas[col])
    assert not any(b[i] * b[s]) and not any(b[h] * b[s])
    vals, vec = np.linalg.eigh(b.T @ b)
    k = vals[1:]
    u = b @ vec[:, 1:]
    cross = 9 * np.sum(u[i] * u[s] * (1 - k / 18) / np.sqrt(k * (1 - k / 36)))
    np.testing.assert_allclose(cross, m.calibration()["cross"], atol=5e-13, rtol=0)


def test_score_transfer_and_sign():
    saved = json.loads(m.OUT.read_text())
    current = m.report()
    data = current["calibration"]
    assert abs(data["parked_gain"]) < 1e-13
    strict, plus = current["comparisons"]
    np.testing.assert_allclose(
        strict["slopes"], -np.array(plus["slopes"]), atol=5e-14, rtol=0
    )
    for row, old in zip(current["comparisons"], saved["comparisons"], strict=True):
        np.testing.assert_allclose(row["slopes"], old["slopes"], atol=1e-12, rtol=0)
        for trial in row["finite"]:
            np.testing.assert_allclose(
                trial["prediction"], trial["driven"], atol=1e-12, rtol=0
            )
        np.testing.assert_allclose(row["finite"][1]["driven"], 0, atol=1e-13)
        eps = 1e-4
        secant = (
            m.direct(data, row["arm"], eps) - m.direct(data, row["arm"], -eps)
        ) / (2 * eps)
        np.testing.assert_allclose(row["slopes"], secant, atol=1e-10, rtol=0)
    g, beta = pi / 4, m.f.J * m.f.CHI
    u = 0.5
    lower = g * beta * (1 / 3 - (g * g + 3 * beta**2 * data["variance"]) / 15)
    slope = -m.f.J * data["delayed"] * lower
    assert -strict["slopes"][2] > slope > 0.000268
    assert (
        -strict["finite"][2]["driven"][2]
        > u * exp(-u * u / (2 * data["variance"])) * slope
        > 0.00013
    )
