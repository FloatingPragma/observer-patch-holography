"""Control phases, the two-distance reduction and an uncontrolled return."""

import json
from math import pi
from pathlib import Path

import numpy as np

from ...runner import check
from . import wait


EDGES = ((16, 12), (0, 16))


def test_replay():
    saved = json.loads(Path(wait.__file__).with_suffix(".json").read_bytes())
    check(wait.read(), saved)
    assert abs(saved["chi"] - 1 / 108) < 1e-13
    assert saved["lower"]["actual_return"] - saved["upper"]["actual_return"] > 0.048


def test_release_and_idle():
    for label in (4, 5):
        d = 0 if label == 4 else 1 / 12
        for active in (-pi / 2, 0, 0.1, pi):
            nominal = wait.trial(EDGES, label, active=active)
            for rest in (-3, 1, 221):
                shifted = wait.trial(EDGES, label, rest=rest, active=active)
                check(shifted, nominal)
            other = wait.trial(EDGES, label, active=active, control=0.73)
            assert (
                abs(
                    nominal["plus_probabilities"][0][0]
                    - other["plus_probabilities"][0][0]
                )
                > 0.01
            )
            w = np.hypot(pi / 4, d / 2)
            ratio = np.exp(-1j * (active + pi / 4 + 1.5 * d)) * (
                np.cos(w) - 0.5j * d * np.sinc(w / pi)
            )
            for result in (nominal, other):
                assert abs(complex(*result["ratio"]) - ratio) < 1e-13
                assert abs(result["predicted_return"] - result["actual_return"]) < 1e-13
                if label == 4:
                    p = 3 / 8 - (np.cos(active) - np.sin(active)) / 4
                    assert abs(result["actual_return"] - p) < 1e-13


def test_reference_is_falsifiable():
    field = wait.trial(EDGES, 5, field_idle=True)
    assert field["actual_return"] - field["predicted_return"] > 0.045
    r = complex(*field["ratio"]) * np.exp(-2j / 12)
    assert abs(r - complex(*wait.trial(EDGES, 5)["ratio"])) < 1e-14
