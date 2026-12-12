"""Cross-check on four flux sums, without the 166-contact update."""

import json
import numpy as np
from sympy import sympify
from . import read as r


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def totals(pulses, t):
    # Merge parallel links, orient by endpoint order.
    ends = [(0, 2), (1, 2), (0, 3), (1, 3), (2, 3)]
    C = np.array([np.eye(4)[i] - np.eye(4)[j] for i, j in ends])
    mult = np.array([1, 1, 5, 5, 4])
    area = np.array([1, 1, 1, 19])
    e = C[:, :3] @ pulses[0]
    b = -(C.T @ (mult * e)) / (3 * area)
    e = e + C @ b / 3 + C[:, :3] @ pulses[1]
    rows = []
    for i in range(3):
        step = b - (C.T @ (mult * e)) / (3 * area)
        electric = e * e - t * e * (C @ b) / 3
        # Product form at t=0, seam-only mixed term at t=1.
        rows.append(
            (area * b * (t * b + (1 - t) * step) + abs(C.T) @ (electric * mult) / 2)
            / 36
        )
        b = step
        e = e + C @ b / 3
    return np.array(rows)


def test_hidden_fourth_and_scale_bound():
    data = json.loads((r.HERE / "readings.json").read_text())
    for t in (0, 0.125, 0.5, 0.9, 1):
        pulse = []
        for row in data["test"]:
            measured = totals(row["turns"], t)
            recorded = np.array(
                [
                    [float(sympify(x).subs(r.T, t)) for x in frame]
                    for frame in row["shares"]
                ]
            )
            np.testing.assert_allclose(measured, recorded, atol=1.0e-10)
            pulse.append(np.diff(measured, 2, axis=0)[0])
        a, b, c, d = pulse
        np.testing.assert_allclose(2 * b + 72 * a - c, d, atol=1.0e-10)
        M = np.array([a / 3, b / (1071 / 2), c / (1287 / 2)])[:, :3]
        assert np.linalg.norm(np.linalg.inv(M), ord=np.inf) < 16
        # Assign all stations one point. Current conservation alone is blind.
        np.testing.assert_allclose(np.sum(pulse, axis=1), 0, atol=1.0e-10)
        M[0] *= (79 - 13 * t) / (27 * (2 + t))
        assert np.linalg.norm(np.linalg.inv(M), ord=np.inf) < 20


def test_projected_balance():
    g, s = 1.25, 0.75
    # Two-cell signed impulse and its return. A support error at one
    # cell is invisible to the unprojected energy measurement alone.
    energy = np.array([8.0, 4.0])
    current = np.array([0.25, -0.25])
    p = np.array([3.0, -3.0])
    impulse = np.array([-1.0, 1.0])
    x = g * energy - s * p
    y = g * (energy - current) - s * (p - impulse)
    k = g * current - s * impulse
    np.testing.assert_allclose(y - x + k, 0)
    y[0] += 0.125
    np.testing.assert_allclose(-(y - x + k) / s, [-1 / 6, 0])
