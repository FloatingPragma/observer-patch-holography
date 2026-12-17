"""Falsifiable action reconstruction at the first visits of the two arms."""

import json

import numpy as np
import pytest

from . import fork_action as action
from . import fork_bounds as proof


@pytest.mark.parametrize(
    ("name", "key"), [("strict", "strict_negative"), ("prepared", "supplied_positive")]
)
def test_local_rates_and_absolute_weights(name, key):
    obs = json.loads(action.OUT.read_bytes())
    assert obs["manifest"] == action.f.archive.stream.PIN
    info = obs[name]
    m, p = action.first_actions(info["label"])
    assert abs(p - info["first_E_escape"]) < 1e-13
    assert np.max(abs(m - info["unequal_EA_AB_BD_AC"])) < 1e-13
    s = np.hypot(action.G, info["charge"] ** 2 / 216)
    assert abs(p - (action.G * np.sin(s) / s) ** 2) < 1e-13
    assert np.max(abs(m - action.predicted(p))) < 1e-13
    assert abs(np.linalg.det(m) + p * (1 - p) ** 2 * (1 + 2 * p * p)) < 1e-13
    x = np.array([0, 1, 0, 1])
    w = np.linalg.solve(m.T, x)
    assert np.max(abs(w - info["constant_AB_BD_AC_to_inside"])) < 1e-13
    assert abs(w[2] / w[3] - info["BD_to_AC"]) < 1e-13
    assert abs(w[2] + w[3] - info["gain_BD_AC_to_inside"]) < 1e-13
    # Same mean time and same destination frequencies. Test the unobserved direction.
    data = json.loads(proof.OUT.read_bytes())[key]
    t = np.array(data["unit_x_shift_at_fixed_D_and_count"])
    assert abs(action.weights(p) @ m @ t - 1) < 1e-11
    # Unweighted and all-interior replacements fail.
    assert abs((m[2] + m[3]) @ [1, 0, -1, 0]) > 0.24
    assert np.max(abs(m @ [1, 1, -1, -1] - [0, 2 * (1 - p), 0, 0])) < 1e-13


def test_pilot_control():
    # A correct calibration at charge -3 fails for the other charge.
    _, p = action.first_actions(5)
    control, _ = action.first_actions(1)
    assert np.max(abs(action.weights(p) @ control - [0, 1, 0, 1])) > 0.0004
