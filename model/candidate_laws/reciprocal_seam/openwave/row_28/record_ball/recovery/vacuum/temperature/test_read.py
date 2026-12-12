"""Separate loop controls and a clock that really can be timed thermally."""

from fractions import Fraction as Q
import json
from math import acos, cos, exp, log, sqrt

import numpy as np
import sympy as sp

from . import read as r


def test_receipt():
    saved = json.loads((r.HERE / "record.json").read_bytes())
    assert r.read() == saved
    xs = [Q(x) for x in saved["electric_change_at_observer_0"]]
    assert xs == [-Q(x) for x in saved["electric_change_at_hand"]]
    assert xs == [6, Q(4, 3), -Q(1723, 405)]


def test_turns_and_branches():
    cols, n, _ = r.routes.survey.restore()
    _, labels, field, _, _ = r.routes.check(r.routes.deposited(), 2026120202)
    before = labels.copy()
    words, launch = r.source(cols, labels, field)
    for label in range(7):
        for a in labels:
            if a not in r.EDGE:
                labels[a] = label
        _, changed = r.source(cols, labels, field)
        assert changed == launch
    # Reverse the entire sequence starting on an idle copy.
    initial = field.copy()
    for word in reversed(words):
        for a, b in reversed(word):
            r.routes.apply(before, field, a, b)
    assert all(field[e] - initial[e] == -v for e, v in launch.items())
    # Independent scalar spectral response on two distinct completions.
    for size in (8, len(cols)):
        edges = sorted(set().union(*cols[:size]))
        incidence = np.array([[col.get(e, 0) for col in cols[:size]] for e in edges])
        incidence = incidence[incidence.sum(axis=1) == 0, :] * np.sqrt(
            6 / np.array(n[:size])
        )
        k, axes = np.linalg.eigh(incidence.T @ incidence)
        weights = (axes[1] - axes[2]) ** 2 / 2
        expected = [np.dot(weights, 1 - k / 9), np.dot(weights, 1 - k / 3 + k * k / 81)]
        np.testing.assert_allclose(expected, [2 / 9, -1723 / 2430], atol=1e-12, rtol=0)
        mask = k > 1e-10
        y = np.sqrt(k[mask] / (1 - k[mask] / 36))
        var_p = np.dot(weights[mask], y)
        var_q = np.dot(weights[mask], 1 / y)
        assert var_p * var_q > 1 + (47 / 30) / 576
        assert (11 / 18) ** 2 + (7 / 3) ** 2 * var_q / var_p > 1 + 329 / 65610


def test_radius():
    x, y = sp.symbols("x y")

    def cost(a, b):
        return ((a + b) ** 2 + (3 + x) / (1 - x) * (a - b) ** 2) / 4

    assert sp.simplify(cost(x, 1) - 1) == 0
    assert sp.simplify(1 - cost(y, x) - (1 - y) * (y - x**2 - x + 1) / (1 - x)) == 0
    # With deliberately poorer precision the observed point can pass.
    err = Q(1, 125)
    xi = Q(2, 9) + err
    assert abs(xi * xi + xi - 1 + Q(1723, 2430)) < err


def test_heated_single_mode():
    # A single oscillator at a supplied temperature. The launch direction
    # keeps its ellipse. Its first mark alone agrees with the home seam.
    theta = acos(11 / 18)
    x1, x2 = (cos((n + 0.5) * theta) / cos(theta / 2) for n in (1, 2))
    np.testing.assert_allclose([x1, x2], [2 / 9, -59 / 81], rtol=0, atol=1e-14)
    beta = 3
    occupation = 1 / (exp(beta * theta) - 1)
    rate = sqrt(7 / (1 - 7 / 36))
    q = (occupation + 0.5) / rate
    p = (occupation + 0.5) * rate
    nu = sqrt(q * p)
    recovered = log((nu + 0.5) / (nu - 0.5)) / acos((1 + x1) / 2)
    assert abs(recovered - beta) < 1e-12
    assert abs((11 / 18) ** 2 + (7 / 3) ** 2 * q / p - 1) < 1e-12
