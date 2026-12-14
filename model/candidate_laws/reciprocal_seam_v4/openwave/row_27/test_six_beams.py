"""Reciprocal propagation, finite resolution and endpoint cancellation."""

import json
from fractions import Fraction as F
from math import prod
import numpy as np
from . import six_beams as m
from ..row_26.history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_directional_and_average():
    compare(m.read(), DATA, ("tag_hit", "power_half", "lower"))
    # Recover the directed slope independently from the saved launch trials.
    trials = json.loads(m.s.OUT.read_bytes())["trials"]

    def read(name):
        return np.array(trials[name]["tag_hit"]) / m.s.UNIT

    raw = 1.5 * np.stack(
        [
            (read(name) - read("dephased")) * size
            for name, size in zip(
                ("outer", "middle", "inner"), (12, 12, 6), strict=True
            )
        ],
        axis=2,
    )
    lengths = abs(np.subtract.outer(np.arange(6), np.arange(6)))
    table = raw * (2**lengths)[:, :, None]
    assert np.max(abs(table - m.mean_slopes()[0])) < 1e-7
    coeff = np.array(DATA["scale64"])
    assert np.max(abs(32 * (table + table.swapaxes(0, 1)) - coeff)) < 1e-5
    assert np.array_equal(
        coeff[0],
        [
            [0, 0, 0],
            [0, 0, 0],
            [72, 24, 0],
            [84, 144, 60],
            [-6, 216, 174],
            [-132, 96, 36],
        ],
    )
    # Two differently located triangles resolve signed directional effects.
    assert np.max(abs(4 * (table[0, 2] - table[2, 0]) - [-3, 3, 0])) < 1e-6
    assert np.max(abs(4 * (table[1, 3] - table[3, 1]) - [0, -3, 3])) < 1e-6


def test_flat_tangent_rank_and_optical_control():
    a, b, c = np.array(DATA["residuals"][:3])
    assert np.array_equal(a, 12 * np.array([-19, 20, 7]))
    assert np.array_equal(b, 24 * np.array([-21, -4, 1]))
    assert np.array_equal(c, 24 * np.array([-39, -42, -43]))
    assert np.cross(a, b) @ c == -17824 * 12 * 24 * 24
    dist = abs(np.subtract.outer(np.arange(6), np.arange(6)))
    # Genuine constant curvature derivative and arbitrary endpoint factors.
    factors = np.array([-2, 1, 4, 2, 7, -9])
    legitimate = dist**2 + np.add.outer(factors, factors)
    assert not m.residuals(legitimate).any()
    assert m.residuals(legitimate + np.eye(6, k=3)).any()


def test_exact_core_and_resolution():
    # Signed, full-rank perturbation of I/729. Marker subspace eigenvalues
    # change by plus or minus STEP/6, all other eigenvalues remain fixed.
    assert F(1, 729) > F(1, 128 * 6)
    r = np.asarray(DATA["tag_hit"]) / m.UNIT
    gains = 1.5 * (r - 1 / 3)

    def pair(a, b):
        return [a, b], [b, a]

    for i, j in [
        (0, 2),
        (3, 5),
        (2, 3),
        (3, 0),
        (2, 5),
        (0, 3),
        (5, 2),
        (0, 5),
        (5, 0),
    ]:
        inc = (
            F(5, 16)
            if (i, j) in ((0, 3), (5, 2))
            else F(3, 32)
            if abs(i - j) == 5
            else F(0)
        )
        assert abs(gains[1, i, j] / gains[0, i, j] - float(1 + inc / 128)) < 1e-8

    # Worst case per probability even after rounding, evaluated with rationals.
    def product(index, links, sign):
        return prod(
            F(3, 2)
            * (
                F(DATA["tag_hit"][index][a][b], m.UNIT)
                - F(1, 3)
                + sign * (F(2, 10**6) + F(1, m.UNIT))
            )
            for link in links
            for a, b in pair(*link)
        )

    den = [(0, 3), (2, 5)]
    for num in [[(0, 2), (3, 5)], [(0, 5), (2, 3)]]:
        ratio = (
            product(1, den, -1)
            * product(0, num, -1)
            / (product(0, den, 1) * product(1, num, 1))
        )
        assert ratio > F(10007, 10000) ** 4
    assert min(DATA["lower"]) > 1.0007 * m.UNIT
