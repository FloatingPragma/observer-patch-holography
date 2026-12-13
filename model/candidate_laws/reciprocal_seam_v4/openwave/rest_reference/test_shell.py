"""Independently check the velocity test, calibration budget and nonlinear shell."""

from copy import deepcopy
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import shell as s


def saved(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


def test_replay():
    result = s.read()
    check(result, saved(s))
    for pair in result["offsets_2_3_and_reversed"]:
        assert pair["current_lower_inverse_speed_squared"] > 1.3257
        assert pair["gap_upper_inverse_speed_squared"] < 1.2752
    slopes = result["one_branch"]
    assert slopes["mass_squared_1_2"][0] > 3.9978
    assert slopes["mass_squared_2_3"][1] < 3.9968


def test_rival_and_invalid_inputs():
    # A genuine opposite-energy velocity law passing through the measured
    # stationary beat must survive. Vary only the two current comparisons.
    force, sharp = saved(s.force), saved(s.local_force)["native"]["sharp"][0]
    rest = s.gap(sharp, s.EPS)
    rows = []
    for r in force["trials"][2::2]:
        x = deepcopy(r)
        v = 2 * x["p"] / np.hypot(2, 2 * x["p"] / np.sqrt(np.pi / 4))
        a = x["mode_checks"][0]
        a["right"][1] = a["right"][0] + v * sum(a["launch"][:2])
        assert 0 < a["right"][1] < 1
        rows.append(s.motion(x, s.EPS))
    assert not s.compare(*rows, rest)["excluded"]
    with pytest.raises(ValueError):
        s.compare(rows[0], rows[0], rest)
    with pytest.raises(ValueError):
        s.motion(force["trials"][0], 0.1)


def test_readout_errors():
    force = saved(s.force)
    for row in force["trials"]:
        for eps in (s.EPS, 1e-6):
            result = s.motion(row, eps)
            mode = row["mode_checks"][0]
            for signs in product((-eps, eps), repeat=4):
                a, b, x, y = np.array(row["translation"]) + signs
                k = np.arctan2(2 * y - a - b, 2 * x - a - b)
                assert result["X"][0] <= 1 / k**2 <= result["X"][1]
                weight = sum(mode["launch"][:2]) + sum(signs[:2])
                pulse = np.array(mode["right"]) + signs[2:]
                val = (weight / (pulse[1] - pulse[0])) ** 2
                assert result["Y"][0] - 1e-12 <= val <= result["Y"][1] + 1e-12


def test_symbol_and_alias_inequalities():
    for g in (0.13, np.pi / 6, np.pi / 4, 1.21):
        a, b = np.cos(g), 1j * np.sin(g)
        mass = 2 / np.tan(g)
        for p in (0.07, 0.3, 0.9, 1.47):
            z = np.exp(1j * p)
            h = np.exp(-1j * g) * np.array([[a, b * z], [b / z, a]])
            # Remove the common rotation of both branches.
            u = np.exp(1j * (2 * g - np.pi)) * h.T @ h
            energy = np.abs(np.angle(np.linalg.eigvals(u)))
            actual = 2 * np.sin(energy / 2) / np.sin(g)
            impulse = 2 * np.sin(p)
            np.testing.assert_allclose(actual**2 - impulse**2, mass**2, atol=1e-12)
            velocity = impulse / actual[0]
            gap_bound = mass / (np.pi - 2 * g)
            response = velocity**-2 - (mass / (2 * p)) ** 2
            assert gap_bound < 1 + mass**2 / 12 < response
