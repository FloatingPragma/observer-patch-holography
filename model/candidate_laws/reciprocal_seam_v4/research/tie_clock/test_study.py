"""Exact four-site identities, arbitrary-mode phases and boundary checks."""

from math import atan, cos, pi, sin

import numpy as np
from scipy.integrate import quad
import sympy as sp

from ..strings.study import phases
from .study import OUT, check, half_energy, run, split
import json


def test_exact_modes():
    # The triplets and period read the same four-periodic sequences at length 12.
    eye = sp.eye(4)
    swaps = []
    for j in range(4):
        a = eye.copy()
        a.row_swap(j, (j + 1) % 4)
        swaps.append(a)
    layer = [eye, eye]
    meter = [sp.zeros(4), sp.zeros(4)]
    for j, a in enumerate(swaps):
        b = swaps[(j + 1) % 4]
        layer[j % 2] = (eye + sp.I * a) * layer[j % 2] / (1 + sp.I)
        meter[j % 2] += 3 * eye - a - b - a * b * a + sp.I * (-1) ** j * (a * b - b * a)
    for i in (0, 1, -1):
        z = (-1) ** abs(i)
        w = sp.I * (i * sp.sqrt(2) - 1) if i else -1
        u = sp.Matrix([1, w, z, z * w])
        eigen = -sp.I if i else -1
        assert (
            (layer[1] * layer[0] * u - eigen * u).applyfunc(sp.simplify).is_zero_matrix
        )
        for k, q in enumerate(meter):
            val = 4 + 2 * sp.sqrt(2) * i * (-1) ** k
            assert (q * u - val * u).applyfunc(sp.simplify).is_zero_matrix


def test_phase_meter():
    for n in (1, 2, 3, 9):
        for t in (-3, -1, 0, 0.5, 0.8, 1, 2, 6, 11):
            z, _, lam = phases(n, t)
            area = quad(lambda s: n / ((t - s) ** 2 + n * n / 4), 0, 1)[0]
            a, b = (2 * n / ((t - s) ** 2 + n * n / 4) for s in [0, 1])
            assert abs(lam - np.exp(-1j * area)) < 1e-13
            assert (
                abs(lam - (1 - a * b / 8 - 1j * ((a + b) / 4 - a * b / (8 * n))))
                < 1e-13
            )
            assert abs(t - (1 + 2 * n * (1 / a - 1 / b)) / 2) < 1e-12
            p = abs(np.angle(z)) / 2
            lo = half_energy(n, p)
            assert abs(cos(lo) - n * sin(lo) - cos(p)) < 1e-13
            assert (
                abs(
                    area / 2
                    - (lo if 4 * (t - 0.5) ** 2 >= n * n + 1 else 2 * atan(1 / n) - lo)
                )
                < 1e-12
            )


def test_splits_match_direct_scan():
    for n in (2, 3, 6, 9):
        for p in (0.15, 0.7, pi / 2):
            stats = split(n, p)
            assert stats["minimum"] > stats["unwrapped_phase"]
            for row in stats["partitions"]:
                a, b = row["left"], row["right"]
                assert (
                    row["cost"]
                    <= min(
                        2 * (half_energy(a, x) + half_energy(b, p - x))
                        for x in np.linspace(0, p, 101)
                    )
                    + 1e-13
                )
    assert abs(half_energy(2, 0)) < 1e-14


def test_fringe():
    actual = run()
    check(actual, json.loads(OUT.read_text()))
    assert np.allclose([r["equal"] for r in actual["records"]], [1, 0, 1])
    assert np.allclose([r["copied"] for r in actual["records"]], 0.5)
