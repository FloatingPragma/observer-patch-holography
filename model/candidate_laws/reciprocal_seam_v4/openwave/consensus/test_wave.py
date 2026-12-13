"""Independent unequal-order checks for the local wave equation and recoil."""

from itertools import permutations
import json
from math import pi
from pathlib import Path

import numpy as np
import sympy as sp

from ...dynamics import Sector
from ...runner import check
from . import wave


def test_record():
    data = json.loads(Path(wave.__file__).with_suffix(".json").read_bytes())
    check(wave.read(), data)
    for i, case in enumerate(data["cases"]):
        assert abs(case["first_transfer"] - [0.5, 0.25, 1][i]) < 1e-12
        assert abs(case["action_coefficient"] - [2, 3, 0][i]) < 1e-12
        assert (
            abs(complex(*case["inferred_b"]) - (1 - np.exp(-2j * case["rate"])) / 2)
            < 1e-12
        )
        for trial in case["launches"]:
            assert trial["nonzero_neighbors"] > 0
            assert trial["action_residual"] < 1e-12
            if i < 2:
                assert trial["massless_residual"] > 0.05
            else:
                assert trial["massless_residual"] < 1e-12


def test_four_signs_and_local_recurrence():
    for priority in permutations(range(4)):
        order = np.argsort(priority)
        s = Sector(
            [(i, i + 1) for i in order], {i: int(i == 2) * 4 for i in range(5)}, [0] * 4
        )
        idx = np.argsort([w.index(4) for w in s.words])
        # Evolve an independent localized preparation and read the edge
        # just before its visit. The uniform term cancels in differences.
        values = []
        for n in range(4):
            edge = np.zeros(4, complex)
            for a, group in enumerate(s.layers):
                v = s.evolve(n * len(s.layers) + a)[idx]
                for i in group:
                    j = order[i]
                    edge[j] = v[j] - v[j + 1]
            values.append(edge)
        for u, v in zip(values, values[1:]):
            for i in range(4):
                adjacent = sum(
                    (u[j] if priority[j] > priority[i] else v[j])
                    for j in (i - 1, i + 1)
                    if 0 <= j < 4
                )
                assert abs(v[i] + 1j * u[i] - (1 + 1j) * adjacent / 2) < 1e-13
        layers = [[int(order[i]) for i in g] for g in s.layers]
        assert wave.stencil(priority, layers, pi / 4, 2)["action_residual"] < 1e-12


def test_any_partial_strength():
    x, t = sp.symbols("x t", positive=True)
    a = t
    b = -t / 12 - t**3 / 4
    c = t / 360 + t**3 / 12 + t**5 / 8
    u = (a * x**2 + b * x**4 + c * x**6) / 2
    assert (sp.cos(u) - sp.sin(u) / t - sp.cos(x)).series(
        x, 0, 8
    ).removeO().expand() == 0
    assert (c - 2 * b**2 / a).expand() == -t / 90
