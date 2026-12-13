"""Independent pulse, sign and observer controls for the booked cell chart."""

from itertools import combinations
from math import pi

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS

from . import charts


def test_certificate_and_material_probability_bank():
    result = charts.run()
    algebra = result["algebra"]
    assert algebra == dict(
        generator_rank=12,
        response_rank=12,
        brackets=66,
        commuting_pairs=6,
        bracket_rank=11,
        primitive_conjugations=144,
        proper_maps=60,
        signed_lifts=120,
        lifts_commuting_with_charge=4,
        distinct_detector_lifts=87,
        longest_word=9,
    )
    check = result["readings"]
    assert check["maximum_error"] < 5e-12
    assert check["detector_probabilities"] == 904320
    assert check["rank_10_slots"] == [0, 1]
    assert check["rank_11_slots"] == [32, 33, 86, 87]
    assert check["slots_at_rank_12_with_both_arms"] == 114


def test_pulses_lifts_and_sign_control():
    # Compute the opposite ports from graph distance, independent of the code.
    d = np.zeros((12, 12), int)
    for i, j in CELL_SEAMS:
        d[i, j] = d[j, i] = 1
    antipodes = np.linalg.matrix_power(d + np.eye(12, dtype=int), 2) == 0
    assert np.all(antipodes.sum(axis=1) == 1)
    h = charts.booked_generators()
    primitive = []
    for i, j in enumerate(antipodes.argmax(axis=1)):
        theta = 2 * pi / 5
        a = expm(1j * theta * h[i])
        b = expm(-1j * theta * h[j])
        primitive.append(b @ a)
        np.testing.assert_allclose(charts.vertex(i), b @ a, rtol=0, atol=2e-13)
    data = {}
    for perm, word, u in charts.lifts():
        x = np.eye(5)
        for p in word:
            x = primitive[p] @ x
        data.setdefault(perm, []).append(x)
        np.testing.assert_allclose(u, x, rtol=0, atol=2e-13)
        np.testing.assert_allclose(
            x @ h @ x.conj().T, h[list(perm)], rtol=0, atol=2e-13
        )
        np.testing.assert_allclose(
            [np.linalg.det(x[:3, :3]), np.linalg.det(x[3:, 3:])],
            [1, 1],
            rtol=0,
            atol=2e-13,
        )
    # Weak-only records cannot read the difference. A spanning reference can.
    z = np.diag([1, 1, 1, -1, -1])
    ref = np.array([1, 0, 0, 1, 0]) / np.sqrt(2)
    assert len(data) == 60
    for first, second in data.values():
        np.testing.assert_allclose(first.conj().T @ second, z, rtol=0, atol=2e-13)
        assert abs(np.vdot(first @ ref, second @ ref)) < 2e-13
        assert abs(abs(np.vdot(first[:, 4], second[:, 4])) - 1) < 2e-13
    # One missing return pulse changes the conjugation, although it is unitary.
    wrong = expm(2j * pi * h[2] / 5)
    error = wrong @ h @ wrong.conj().T - primitive[2] @ h @ primitive[2].conj().T
    assert abs(error).max() > 0.1


def test_finite_contrast_and_order():
    # Recompute the held comparison directly as a two-outcome vector test.
    h = charts.booked_generators()
    blades = np.asarray([np.array(b, complex) for _, b in charts.probe_blades()])
    eye = np.eye(5).ravel() / np.sqrt(5)
    crossed = 1j * blades.reshape(24, -1) / np.sqrt(5)

    def clicks(u):
        x = u.ravel() / np.sqrt(5)
        plus = (
            0.5
            + (
                abs((eye + crossed).conj() @ x) ** 2
                - abs((eye - crossed).conj() @ x) ** 2
            )
            / 4
        )
        assert np.all((0 <= plus) & (plus <= 1))
        return plus

    theta = pi / 6
    turns = [expm(1j * theta * t) for t in h]
    signal = np.array([clicks(t) - clicks(t.conj().T) for t in turns])
    slopes = np.array([[np.trace(b @ a).real for b in blades] for a in h])
    np.testing.assert_allclose(
        signal,
        2 * np.sin(theta) * (3 + 2 * np.cos(theta)) * slopes / 25,
        rtol=0,
        atol=2e-13,
    )
    assert np.linalg.matrix_rank(signal, tol=1e-12) == 12
    assert np.linalg.matrix_rank(signal - signal.mean(axis=0), tol=1e-12) == 11
    order = np.array([clicks(t @ s) - clicks(s @ t) for t, s in combinations(turns, 2)])
    assert (np.max(abs(order), axis=1) > 1e-10).sum() == 60
