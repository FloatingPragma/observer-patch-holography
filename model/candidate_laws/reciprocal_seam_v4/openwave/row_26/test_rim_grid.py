"""One alternative pitch grid, with no optimality claim.

Only the endpoint probes use the native six holders. The flights are
synthetic, with the same geometry and two offsets as the original test.
"""

import json

import numpy as np

from ..row_27 import cell_current, dispersion_survey as survey
from .test_rim_action_rays import band_mean


def test_wider_pitch_grid():
    gates = survey.visits(json.loads(survey.OUT.read_bytes())["chart"])
    settings = np.pi * np.array([1 / 8, 1 / 4, 1 / 2, 2 / 3])
    raw = [survey.readings(gates, 0 * survey.s.EYE, p) for p in settings]
    k, w = np.array([survey.invert(row) for row in raw]).T
    currents = np.array(
        [cell_current.tomography(gates, p)["positive"] for p in settings]
    )
    v = currents.mean(axis=1)
    np.testing.assert_allclose(k, settings, rtol=0, atol=1e-10)
    np.testing.assert_allclose(np.cos(w), (1 + np.cos(k)) / 2, rtol=0, atol=1e-10)
    assert np.max(abs(currents.T - np.sin(k) / (2 * np.sin(w)))) < 1e-10

    # Exact launches. Propagate absolute errors in the calculated hit
    # probabilities through the pitch quadratures, return and current axis.
    ek, ew, ev = 1.4e-6, 3.1e-6, 2.1e-5
    delta = 1e-11 / survey.H
    assert np.arcsin(3 * np.sqrt(2) * delta) < ek
    for sign in (-1, 1):
        edge = np.arccos(np.sqrt(np.cos(w) ** 2 + sign * 4.5 * delta))
        assert max(abs(edge - w)) < ew
    assert min(2 * np.sin(2 * w)) > 0.968
    ratio = 12 * delta / (1 - 6 * delta)
    assert np.sqrt(3) * (ratio + 24 * delta / 0.968) < ev

    width = np.diff(k)
    a = np.column_stack(
        [np.ones(3), -3 * np.diff(w / v) / width, -3 * np.diff(1 / v) / width]
    )
    inv = np.linalg.inv(a)
    np.testing.assert_allclose(
        abs(inv).sum(axis=1), [35.232813, 13.458775, 17.723639], rtol=0, atol=2e-6
    )
    # Only the last two columns depend on measured knots. Bound the
    # endpoint ratios first, then the uncertain widths of the three bands.
    err = np.column_stack([ev * w + ew * v, np.full(4, ev)]) / (v * (v - ev))[:, None]
    bound = (3 * (err[:-1] + err[1:]) + 2 * ek * abs(a[:, 1:])) / (width - 2 * ek)[
        :, None
    ]
    assert np.linalg.norm(abs(inv) @ bound, np.inf) < 0.03846

    for b in (0, 0.37):
        means = [band_mean(lo, hi, b) for lo, hi in zip(settings, settings[1:])]
        truth = [12 / 35 + 3 * 0.17, 79 / 875, b * 79 / 875]
        np.testing.assert_allclose(inv @ means, truth, rtol=0, atol=2e-9)
