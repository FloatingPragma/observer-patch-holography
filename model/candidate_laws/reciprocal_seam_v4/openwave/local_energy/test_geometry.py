"""Independent checks of the source clock, electric inverse and tangent variation."""

import json
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import geometry


def test_geometry():
    saved = json.loads(Path(geometry.__file__).with_suffix(".json").read_bytes())
    check(geometry.read(), saved)
    # Full two-word matrix with the extra static field included in the price.
    h = np.diag([11, 20]) / 108 + pi / 4 * np.array([[1, -1], [-1, 1]])
    expected = [abs(expm(-1j * n * h)[1, 0]) ** 2 for n in (1, 2, 3)]
    np.testing.assert_allclose(
        expected, saved["bridge"]["lower_at_12"], atol=1e-13, rtol=0
    )
    # Evaluate the magnetic action at opposite fixed-sum area displacements.
    raw = json.loads(geometry.AREA.read_bytes())["readings"]
    price = np.subtract(raw["strict"]["derivative"], raw["parked"]["derivative"])

    def action(t):
        return -price[0] / (29 / 6 - t) - price[7] / (1 + t)

    eps = 1e-5
    slope = (action(eps) - action(-eps)) / (2 * eps)
    assert abs(slope - saved["fixed_sum"]["action_difference"]) < 1e-10
    assert slope > saved["fixed_sum"]["truncation_allowance"]


def test_changed_clock_and_area():
    # The same signed zero-face electric launch changes when only the
    # areas change. The matched phase clock breaks a common rescaling.
    ratio = 33 / 32
    g, chi = pi / 4, ratio / 108
    h = np.diag([0, 9 * chi]) + g * np.array([[1, -1], [-1, 1]])
    first, second = [abs(expm(-1j * n * h)[1, 0]) ** 2 for n in (1, 2)]
    g2, chi2, _ = geometry.infer_clock(first, second)
    assert abs(g2 - g) < 1e-12 and abs(chi2 - chi) < 1e-12
    # Distinct oscillator gains and unknown offsets. Use the signed
    # electric recurrence and square the actual electric amplitudes.
    lam = np.array([0.2, 0.5, 0.9]) / ratio**2
    e = [np.ones(3), 1 - lam]
    for _ in range(3):
        e.append((2 - lam) * e[-1] - e[-2])
    s = np.asarray(e) ** 2 + [5.0, 6.0, 7.0]
    inferred, held = geometry.infer_lines(s[:4])
    np.testing.assert_allclose(inferred, lam, rtol=0, atol=1e-12)
    np.testing.assert_allclose(held, s[4], rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="Unresolved"):
        geometry.infer_lines(np.ones((4, 3)))
