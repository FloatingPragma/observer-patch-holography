"""Checks on marker records, branch selection and local boundary changes."""

import json
import numpy as np

from ..row_26 import mechanical_wall as wall
from ..row_26.history_check import compare
from . import cell_current as c, dispersion_survey as d

DATA = json.loads(c.OUT.read_bytes())


def test_replay_and_flux():
    compare(c.read(), DATA)
    assert DATA["chart"] == d.s.chart()
    gates = d.visits(DATA["chart"])
    for row in DATA["pitches"]:
        k = row["k"]
        v = np.sign(k) * np.sqrt((1 + np.cos(k)) / (3 + np.cos(k)))
        assert abs(row["derivative"] - v) < 1e-12
        np.testing.assert_allclose(
            row["fixed_inputs"]["positive"], v, atol=1e-10, rtol=0
        )
        for sign, ray, record in zip((-1, 1), c.modes(k), row["branches"], strict=True):
            target = sign * v
            phase = np.exp(-1j * sign * np.arccos((1 + np.cos(k)) / 2))
            np.testing.assert_allclose(
                c.symbol(k) @ ray, phase * ray, atol=1e-14, rtol=0
            )
            np.testing.assert_allclose(record["current"], target, atol=1e-10, rtol=0)
            for _, source in d.s.launches():
                raw = c.stops(gates, k, ray, source - d.s.EYE / 6)
                np.testing.assert_allclose(raw, record["hits"], atol=1e-15, rtol=0)
            # Independent signed probabilities from all six marker words.
            beam = d.s.A.conj().T @ d.launch(k, ray)
            z = np.zeros(729, complex)
            z[3 ** np.arange(5, -1, -1)] = beam
            for step, layer in enumerate((wall.A + wall.B, wall.A)):
                z = wall.turn(z, layer)
                hit = (wall.WORDS[1:5] == 1) @ (abs(z) ** 2)
                actual = 1 / 3 + d.H * (hit[:, None] - 1 / 6) * [-1, 1]
                np.testing.assert_allclose(
                    record["hits"][step], actual, atol=1e-15, rtol=0
                )
                assert abs(hit[1] + hit[2] - 1 / 3) < 1e-14


def test_changed_guide():
    # The common rotation of E, D and the dephased blank makes every
    # single-site marginal uniform. Average only the three cyclic shifts
    # here, enough to verify single-site colour probabilities.
    cases = dict(wall.launches())
    for key in ("even_inner", "diluted_three", "dephased"):
        for second in (wall.B, wall.HELD):
            z = wall.turn(cases[key], wall.A + second)
            for columns in (z, wall.turn(z, wall.A)):
                mass = np.sum(abs(columns) ** 2, axis=1)
                hit = sum((wall.WORDS == j) @ mass for j in range(3)) / 3
                np.testing.assert_allclose(hit, 1 / 3, atol=1e-15, rtol=0)
    for sign, record in zip((-1, 1), DATA["held_288_pi_over_two"], strict=True):
        left, right = (sign * np.sqrt(3) - 1) / 4, sign / np.sqrt(3)
        np.testing.assert_allclose(
            record["current"], [left, left, right, right], atol=1e-10, rtol=0
        )


def test_current_operator():
    # Independent differentiation of i*A(k)*B in the interior.
    p = np.diag([1, 0])
    b = np.array([[1, 1j], [1j, 1]]) / (1 + 1j)
    for k in np.linspace(-np.pi, np.pi, 41):
        u = c.symbol(k)
        du = np.array([[0, -np.exp(-1j * k)], [np.exp(1j * k), 0]]) @ b * 1j / (1 + 1j)
        np.testing.assert_allclose(
            1j * u.conj().T @ du,
            u.conj().T @ p @ u - b.conj().T @ p @ b,
            atol=1e-14,
            rtol=0,
        )


def test_additional_rim_pitch():
    gates = d.visits(DATA["chart"])
    k = np.pi / 4
    current = c.tomography(gates, k)["positive"]
    target = np.sqrt((2 + np.sqrt(2)) / (6 + np.sqrt(2)))
    np.testing.assert_allclose(current, target, atol=1e-10, rtol=0)


def test_error_bounds():
    delta = 1e-10 / d.H
    gain = 12 * delta / (1 - 6 * delta)
    assert gain < 4e-5
    angles = [d.stencil(k, 0.5)["omega"] for k in (*d.PITCH, np.pi / 4)]
    shortest = min(2 * np.sin(2 * w) for w in angles)
    assert shortest > 0.968
    assert np.sqrt(3) * gain + 24 * np.sqrt(3) * delta / shortest < 0.00021
