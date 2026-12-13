"""Independent contact, launch reference, alias and precision checks."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import calibrated as c
from ...runner import check

SAVED = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(c.read(), SAVED)


def test_isolated_rates_and_mark():
    marked = []
    for row, delta in zip(SAVED["calibration"], (8 / 108, -16 / 108), strict=True):
        h = np.pi / 4 * np.array([[1, -1], [-1, 1]]) + np.diag([0, delta])
        a, b = expm(-1j * h)[:, 0]
        rates = [abs(b) ** 2, abs(a - b) ** 2 / 2]
        np.testing.assert_allclose(rates, row["rates"], atol=1e-14, rtol=0)
        assert abs(row["selected"] - 1 / 3) < 1e-14
        # A mark of the hop separates the two terms in the odd comparison.
        marked.append([rates[0], (abs(a) ** 2 + abs(b) ** 2) / 2])
    assert abs(float(c.fit(marked)["chi"].mid)) < 1e-14


def test_reference_at_whole_sweeps_only():
    data, spaces, ids = c.e.m.sector(12)
    v, cost, _, _ = c.e.setup(data, spaces, ids)
    swaps, d = c.e.projection()
    x = v[:, :, 0]
    mask, ref = c.reference(x, data[0], data[3], cost, d)
    assert np.count_nonzero(x[mask]) == 2
    assert abs(np.vdot(ref, x[mask]) - 2 / 9) < 1e-14
    assert np.linalg.norm(ref @ d) < 1e-14
    odd = (np.eye(5) - swaps[2]) / 2
    assert abs(np.linalg.norm(ref @ odd) ** 2 - 2 / 3) < 1e-14
    gate = expm(-1j * np.pi / 2 * odd)
    assert np.linalg.norm(ref @ gate @ d) > 0.5
    np.testing.assert_allclose(
        ref @ np.linalg.matrix_power(gate, 4), ref, atol=1e-14, rtol=0
    )


def test_precision_and_control():
    dg, dc = 1.28e-8, 2.97e-9
    for name, value, error in [("g", np.pi / 4, dg), ("chi", 1 / 108, dc)]:
        lo, hi = SAVED["intervals"][name]
        assert value - error < lo < value < hi < value + error
    assert SAVED["intervals"]["offset"][0] < 0 < SAVED["intervals"]["offset"][1]
    budget = 56 * (232 * dc + 10 * dg) + 2 * np.sqrt(2) * 1e-5
    assert budget < 0.000075
    p, q = np.array(SAVED["observed"])[-3:].T
    z = 2 * p - 1 + 1j * (2 * q - 1)
    assert np.min(abs(z)) > 0.0007
    assert 4 * np.arcsin(budget / 0.0007) < 0.43
    assert abs(np.angle(z[2] * z[0] / z[1] ** 2)) > 2.97
    assert abs(SAVED["no_electric"][3][0] - SAVED["observed"][3][0]) > 0.00179
