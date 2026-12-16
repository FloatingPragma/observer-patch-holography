"""Prescribed six-word inputs, then the registered forward visits without a filter."""

from cmath import exp
from itertools import product
from math import cos, hypot, pi, sin

import numpy as np

from . import q_release as q

G = pi / 4
CHI = 1 / 108
TOL = 4e-14


def launch(panel, ids, b, c, d):
    # Inverse BC columns specified by preparation coefficients, not a reverse clock.
    ad, ac, bd, bc = ids
    v = np.zeros(6, complex)
    v[[ad, bc]] = exp(9j * CHI) * np.array([1, d])
    for i, amp, j in ((ac, b, 4 * CHI), (bd, c, 12 * CHI)):
        w = hypot(G, j)
        phase = 1j * amp * exp(1j * (9 * CHI + G + j))
        v[i] = phase * (cos(w) - 1j * j * sin(w) / w)
        v[panel.swaps[0, i]] = -1j * phase * G * sin(w) / w
    return v / np.sqrt(1 + b * b + c * c + d * d)


def check(panel, ids, b, c, d):
    norm2 = 1 + b * b + c * c + d * d
    v = launch(panel, ids, b, c, d)
    u = panel.evolve(1, v)
    w = panel.evolve(2, v)
    target = np.zeros(6, complex)
    target[ids] = np.array([1, 1j * b, 1j * c, d]) / np.sqrt(norm2)
    np.testing.assert_allclose(u, target, rtol=0, atol=TOL)
    answers = abs(w[ids]) ** 2
    expected = np.array(
        [1 - b - c - d, 1 + b - c + d, 1 - b + c + d, 1 + b + c - d]
    ) ** 2 / (4 * norm2)
    np.testing.assert_allclose(answers, expected, rtol=0, atol=TOL)
    assert abs(answers.sum() - 1) < TOL
    assert abs(answers[1:3].sum() - 0.5 - (d - b * c) / norm2) < TOL
    for state in (v, u):
        cost = panel.work(state, (0,))["total"] / 6
        assert abs(cost - 9 * CHI - G * (b * b + c * c) / norm2) < TOL
    for state in (u, w):
        price = panel.work(state, (1, 2))
        assert max(abs(x) for x in price["swap_means"]) < TOL
        assert abs(price["total"] / 6 - 9 * CHI - 2 * G) < TOL
    return v, u, answers


def test_three_directions_and_meter_controls():
    _, homes, panel, ids = q.apparatus()
    heavy = panel.swaps[0, ids[1:3]]
    for i, expected in zip([*ids, *heavy], (16, 16, 16, 16, 24, 40), strict=True):
        e = q.sharp(homes, panel, i, False)
        assert sum(v * v for v in e.values()) == 2 * expected
    phase = np.array(
        [
            (-1) ** sum(w[panel.owners.index(homes[j])] == 1 for j in "AD")
            for w in panel.words
        ]
    )
    assert [panel.fluxes[i] for i in ids] == [
        (1, -2, 2),
        (1, -2, -2),
        (1, 2, 2),
        (1, 2, -2),
    ]
    reference, _, zero = check(panel, ids, 0, 0, 0)
    assert abs(abs(reference[0]) ** 2 - 1) < TOL
    np.testing.assert_allclose(zero, 0.25, atol=TOL, rtol=0)
    # A sharp intermediate order erases both biases.
    outer = (
        np.column_stack([panel.evolve(2, z) for z in np.eye(6)])
        @ np.column_stack([panel.evolve(1, z) for z in np.eye(6)]).conj().T
    )
    np.testing.assert_allclose(
        abs(outer[np.ix_(ids, ids)]) ** 2, 0.25, rtol=0, atol=TOL
    )
    t = 0.25
    initial = []
    differences = []
    for k in (1, -1, 0):
        group = []
        for s in (1, -1):
            b, c, d = (s * t, s * k * t, k * t * t) if k else (0, 0, s * t)
            v, u, answers = check(panel, ids, b, c, d)
            if k:
                initial.append(abs(v) ** 2)
                np.testing.assert_allclose(
                    phase * v, launch(panel, ids, -b, -c, d), rtol=0, atol=TOL
                )
                assert sum(abs(v[heavy]) ** 2) > 0.05
                # Dropping those two words breaks the all-closure claim.
                stripped = v.copy()
                stripped[heavy] = 0
                stripped /= np.linalg.norm(stripped)
                assert sum(abs(panel.evolve(2, stripped)[heavy]) ** 2) > 0.02
                product_sign = np.vdot(u, u[panel.swaps[1, panel.swaps[2]]]).real
                assert abs(product_sign - 4 * b * c / (1 + t * t) ** 2) < TOL
            group.append(answers)
        differences.append(group[0] - group[1])
    np.testing.assert_allclose(initial, [initial[0]] * 4, atol=TOL, rtol=0)
    np.testing.assert_allclose(
        differences,
        [
            np.array([-120, 0, 0, 120]) / 289,
            np.array([0, 120, -120, 0]) / 289,
            np.array([-4, 4, 4, -4]) / 17,
        ],
        rtol=0,
        atol=TOL,
    )
    assert np.linalg.matrix_rank(differences) == 3


def test_exact_extra_exposure_and_bias_bound():
    _, _, panel, ids = q.apparatus()
    # First generator compressed to the four required switch words.
    first = panel._generator((0,))[np.ix_(ids, ids)]
    np.testing.assert_allclose(
        first - 9 * CHI * np.eye(4), G * np.diag([0, 1, 1, 0]), atol=TOL, rtol=0
    )
    for b, c, d in product((-0.5, 0.25), repeat=3):
        _, _, z = check(panel, ids, b, c, d)
        r = (b * b + c * c) / (1 + b * b + c * c + d * d)
        assert abs(z[0] - z[3]) + abs(z[1] - z[2]) <= 2 * np.sqrt(r * (1 - r)) + TOL
    _, _, z = check(panel, ids, 1, 0, 0)
    assert abs(abs(z[0] - z[3]) + abs(z[1] - z[2]) - 1) < TOL
