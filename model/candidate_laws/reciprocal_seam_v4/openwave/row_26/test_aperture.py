"""Independent checks of the field-only source diagnostic."""

import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import linprog

from . import aperture


def test_discrete_positive_sources():
    result = aperture.read()
    assert result == json.loads(
        Path(aperture.__file__).with_suffix(".json").read_bytes()
    )
    assert result["guarded_ratio"][0] > 2.1438 > 1.802 > result["guarded_ratio"][1]
    s = np.array(result["slopes"])
    a = np.array(result["nominal"])
    # The kernel vector is piecewise linear in cos(theta), so rings at
    # the break points generate every possible vector of readings.
    A = np.maximum(0, np.r_[1, np.cos(a[:-1])] - np.cos(a[:, None])) / np.sin(
        a[:, None]
    )
    for width, name in [(np.ones_like(s), "minimum_absolute"), (s, "minimum_relative")]:
        answer = linprog(
            [0, 0, 0, 0, 1],
            A_ub=np.column_stack((np.vstack((A, -A)), -np.tile(width, 2))),
            b_ub=np.r_[s, -s],
        )
        assert answer.success
        assert_allclose(answer.fun, result["sharp"][name], atol=1e-10)


def test_adjusted_apertures():
    t = json.loads(Path(aperture.__file__).with_suffix(".json").read_bytes())
    case = t["flexible"]
    angles = case["central_angles"]
    y = case["central_product"] * np.tan(np.array(angles) / 2)
    s = np.array(t["slopes"])
    for a, (left, r) in zip(angles, t["windows"], strict=True):
        assert left - 1e-10 <= a <= r + 1e-10
    assert_allclose(y - s, case["central_corrections"], atol=1e-12)
    assert abs(y - s).max() < 0.021712
    # Even the most favourable pair of angular choices fails below this error.
    lower = (s[0] - 0.02171) / np.tan(t["windows"][0][1] / 2)
    upper = (s[-1] + 0.02171) / np.tan(t["windows"][-1][0] / 2)
    assert lower > upper
    assert 0.08685 < case["minimum_relative"] < 0.08686
    ratio = (1 - 0.08685) * s[0] / np.tan(t["windows"][0][1] / 2)
    assert ratio > (1 + 0.08685) * s[-1] / np.tan(t["windows"][-1][0] / 2)
