"""Check the source, the invisible circulation and a sensitive release."""

import json
from math import hypot, pi, sin

import numpy as np
import pytest

from . import field_loop as fl


def test_offline_and_corrupt_input():
    receipt = json.loads(fl.OUT.read_text())
    fl.check(fl.run(), receipt)
    raw = receipt["bytes_by_file"]
    raw["electric.i8"] = "01" + raw["electric.i8"][2:]
    with pytest.raises(ValueError, match="source records"):
        fl.contacts(raw)


def test_cycle_kernel_and_open_control():
    loop = fl.contacts(fl.read()[1])
    assert [x["stop"] for x in loop] == [x["start"] for x in loop[1:] + loop[:1]]
    assert [x["primary"] for x in loop] == [3, 0, 0, 0, 0, 0]
    # Build the signed boundary directly from the two reported addresses.
    keys = [x["start"] for x in loop]
    d = np.eye(6)
    for j, x in enumerate(loop):
        d[keys.index(x["stop"]), j] -= 1
    assert np.linalg.matrix_rank(d) == 5
    np.testing.assert_array_equal(d @ np.ones(6), np.zeros(6))
    np.testing.assert_array_equal(d[:, 0], fl.divergence(np.eye(6)[0]))
    assert np.count_nonzero(d @ [1, 1, 1, 1, 1, 0]) == 2
    loop[1]["idle"][0] += 1
    with pytest.raises(ValueError, match="reset"):
        fl.trial(loop, 0)


@pytest.mark.parametrize("f", [-108, -3, -2, -1, 0, 7, 108])
def test_isolated_energy_and_charge(f):
    result = fl.trial(fl.contacts(fl.read()[1]), f)
    g = pi / 4
    d = (2 * f + 3) / 72
    w = hypot(g, d)
    p = (g * sin(w) / w) ** 2
    tol = 2e-12
    assert abs(result["electric_change"] - 2 * d) < tol
    assert abs(result["isolated_gap"] - 2 * w) < tol
    assert abs(result["intact_excess"] - (w + g)) < tol
    assert abs(result["sharp_spread"] - g) < tol
    assert abs(result["plus_three_excess"] * result["zero_excess"] - g * g) < tol
    assert abs(result["lower_at_H_after_one"] - p) < tol
    q = np.array([[-3, 0], [0, -3]])
    dist = np.array([p, 1 - p])
    cov = q.T @ np.diag(dist) @ q - np.outer(dist @ q, dist @ q)
    assert abs(cov[0, 0] - result["H_charge_variance"]) < tol
    assert abs(cov.sum()) < tol
