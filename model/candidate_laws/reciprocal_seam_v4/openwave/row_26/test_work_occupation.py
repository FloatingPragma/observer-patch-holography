"""Clocked contrast, positive square root and a full-colour singular control."""

from fractions import Fraction as Q
from math import pi, sqrt

import numpy as np

from . import mechanical_wall as wall, phase_source as source, work_translation as wave


def dark(x, k, matrix):
    return np.linalg.norm(x - np.linalg.matrix_power(matrix, k) @ x) ** 2 / 4


def test_marker_and_interior():
    f, q = source.F, source.Q
    eye = np.eye(6)
    d2 = eye + 0.5j * (f - f.conj().T)
    n2 = 4 * (eye - f).conj().T @ (eye - f)
    np.testing.assert_array_equal(q @ q, n2 @ d2)
    # Existing one-marker phase reader, with both signs of cos(theta).
    for v in source.modes().T:
        cost = np.vdot(v, q @ v).real
        d = sqrt(np.vdot(v, d2 @ v).real)
        assert abs(cost / d - 4 * sqrt(dark(v, 1, f))) < 1e-12
    # The repeated interior uses B first. Only the central returns are used.
    for k in wave.K:
        for b in (-1, 1):
            data = wave.records(wave.launch(k, b))
            dz = np.array(data["returning"]) - data["launch"]
            weight = wave.infer(data["odd"])["weight"]
            assert abs(2 * sqrt(3) * np.linalg.norm(dz) - weight) < 2e-13


def occupation():
    # D=4 sin theta on the marker. Integer spectral projectors with the
    # denominators still outside give independent end-to-end elements.
    d = 2j * (source.F - source.F.conj().T)
    weight = np.zeros_like(source.F)
    for h, entry in zip([0, 1, 3, 4], [0, -2, -6, -8], strict=True):
        y = source.Q.copy()
        den = 1
        for k in (0, 1, 3, 4):
            if h != k:
                y = y @ (d - k * np.eye(6))
                den *= h - k
        assert y[0, 5] == entry
        weight += y / (den * sqrt(1 + h / 4))
    return weight


def test_separated_sign():
    n = occupation()
    assert -0.01362 < n[0, 5].real < -0.01361
    assert n[0, 5].imag == 0 and source.Q[0, 5] == 0
    x, y = np.eye(6)[[0, 5]]
    u, v = (x + y) / sqrt(2), (x - y) / sqrt(2)
    assert 0.02722 < np.vdot(v, n @ v).real - np.vdot(u, n @ u).real < 0.02724


def test_same_marker_count_and_second_moment():
    m = source.modes()
    alt = m[:, 3]
    pair = m[:, [1, 4]] / sqrt(2)
    for v, p2, n in [(alt, 1, 2 * sqrt(2)), (pair, 1 / 16, sqrt(5))]:
        assert abs(dark(v, 1, source.F) - 0.5) < 1e-13
        assert abs(dark(v, 2, source.F) - p2) < 1e-13
        assert abs(np.vdot(v, occupation() @ v).real - n) < 1e-13


def determinant(sites):
    a, b, c = wall.WORDS[list(sites)]
    return (b - a) * (c - a) * (c - b) // 2


def test_singular_full_colour_control():
    x = determinant((0, 1, 4)) * determinant((2, 3, 5)) - determinant(
        (0, 2, 3)
    ) * determinant((1, 4, 5))
    y = wall.one_visit.three()
    for v, n, a, b, q in [(x, 48, -1j, -1, 9), (y, 12, -1j, -1j, 7)]:
        assert np.vdot(v, v) == n
        np.testing.assert_array_equal(wall.turn(v, wall.A), a * v)
        np.testing.assert_array_equal(wall.turn(v, wall.B), b * v)
        assert abs(wall.score(v[:, None] / sqrt(n)) - q) < 1e-12
    assert np.array_equal(wall.turn(x, wall.A + wall.B), 1j * x)
    # A half mixture of the blank and the three-marker input.
    v = np.column_stack((np.eye(729)[:, 0], y / sqrt(12))) / sqrt(2)
    for j, p in enumerate([0.5, 0, 0.5, 0], 1):
        assert (
            abs(np.linalg.norm(v - wall.turn(v, (wall.A + wall.B) * j)) ** 2 / 4 - p)
            < 1e-13
        )


def test_four_sweep_interval():
    h = 4
    coeff = [Q(32, 4 * j * j - 1) for j in range(1, h + 1)]
    tail = Q(16, 2 * h + 1)
    assert sum(coeff) + tail == 16
    assert coeff[1] > tail + 2 * sum(coeff) * Q(1, 100)

    def interval(hits):
        low = sum(a * b for a, b in zip(coeff, hits, strict=True)) / pi
        return low, low + float(tail) / pi

    for p, n in [(1, 2 * sqrt(2)), (0, 2)]:
        low, high = interval([0.5, p, 0.5, 0])
        assert low < n < high
