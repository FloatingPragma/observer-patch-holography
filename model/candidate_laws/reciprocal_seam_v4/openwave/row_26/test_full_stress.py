"""Check the calibration, zero-gain control and branch-slope discrimination."""

import json

import numpy as np

from . import full_branches, full_stress as s


def test_exact_calibration_and_tail():
    data = full_branches.read()
    assert data["ranks"][:10].count(21) == 1 and 21 not in data["ranks"][10:]
    assert data["double"] == [12, 13]
    out = s.read()
    assert out == json.loads(s.OUT.read_bytes())
    assert out["low"]["initial"] == 1 and out["low"]["first_change"] == 6
    assert out["high"]["initial"] == -1 and out["high"]["first_change"] == 9
    assert min(out[j]["leader_over_opposed_milli"] for j in ("low", "high")) > 1700


def test_independent_gibbs_and_zero_control():
    data = json.loads(s.SOURCE.read_bytes())
    B = np.array(data["B"]) / s.S
    xy = np.array(data["xy"]) / s.S
    ranks = np.asarray(data["ranks"])
    assert np.all((B >= 0) & (B <= 1)) and np.all((xy >= 0) & (xy <= 1))
    low = (1 - 1 / np.sqrt(7)) / 2
    prices = np.array([0, low, 1 - low, 1])
    q = xy @ np.array([1, 6]) / 7
    assert np.max(abs(q - B @ prices)) < 3e-9
    assert abs(q[12] - q[13]) > 0.31
    assert np.max(abs(ranks @ B - 9 * np.array(s.MID))) < 2e-7

    def slopes(t):
        z = (ranks * np.exp(-t * q)) @ B / (9 * np.array(s.MID))
        return np.log(z[0] / z[1:]) / prices[1:]

    # At zero both modular derivatives vanish. At 6, the three estimates
    # of one common middle gain disagree despite a whole-register Gibbs law.
    assert np.max(abs(slopes(0))) < 2e-8
    np.testing.assert_allclose(
        slopes(6), [2.78677762, 2.72278127, 2.69999016], rtol=0, atol=5e-8
    )
    for n in (1, 2):
        l0, l1 = s.multiplier(n)
        assert l0 < s.S * prices[n] < l1
