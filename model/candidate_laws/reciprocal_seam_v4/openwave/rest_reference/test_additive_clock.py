"""Test the two discrete conventions against the independent continuous lift."""

import json
from math import cos, pi
from pathlib import Path

import numpy as np

from . import charge_lift as lift

PANELS = json.loads(Path(lift.__file__).with_suffix(".json").read_bytes())["panels"]


def test_contact_arcs_and_repeats():
    assert len(PANELS) == 12
    for panel in PANELS.values():
        sector, _ = lift.r.c.launch_floor.setup(panel["setting"])
        assert 0 <= min(sector.electric) <= max(sector.electric) <= 1 / 6
        assert len(panel["lines"]) == 6
        for line, q in zip(panel["lines"], panel["phase_per_sweep"], strict=True):
            a, b = line["visits"]
            d = a["mean"] + b["mean"]
            assert abs(q - a["angle"] - b["angle"]) < 1e-12
            assert 0 < q < 2 * (1 / 6 + pi / 2)
            assert abs(a["modulus"] - b["modulus"]) < 1e-12
            assert abs(d - q) < 0.14059
            # Still below the nearest-turn boundary with both error allowances.
            assert 22 * (abs(d - q) + 2 * 0.000092 + panel["phase_radius"]) < pi
            assert 14 * (abs(a["angle"] - b["angle"]) + 0.000246) < pi


def test_two_distinct_failures_of_global_readout():
    a, b = PANELS["panel_00"]["lines"][3]["visits"]
    phases = np.array([a["angle"], b["angle"]])
    z = np.array([a["modulus"], b["modulus"]]) * np.exp(1j * (phases.mean() - phases))
    # Average the two products, or take the product of independent averages.
    assert -0.001163 < (z**15).mean().real < -0.001162
    assert 0.01494 < (z.mean() ** 15).real < 0.01495
    delta = abs(phases[0] - phases[1]) / 2
    assert pi / 2 < 15 * (delta - 0.000123) < 15 * (delta + 0.000123) < pi
    assert ((a["modulus"] - 0.000092) * cos(delta + 0.000123)) ** 15 > 0.0148
    panel = PANELS["panel_06"]
    a, b = panel["lines"][3]["visits"]
    difference = a["mean"] + b["mean"] - panel["phase_per_sweep"][3]
    assert abs(a["angle"] - b["angle"]) < 1e-12
    assert 3.23339 < 23 * difference < 3.23340
    assert 23 * (difference - 2 * 0.000092 - panel["phase_radius"]) > pi
