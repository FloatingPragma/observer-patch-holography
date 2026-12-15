"""Independently test frame geometry, pulse projection and exclusion bounds."""

import json
from math import cosh, sinh, sqrt

import numpy as np
import pytest

from . import boost_dial as b


def test_geodesics_and_coverage():
    eta = np.diag([-1, 1, 1, 1])
    for g in b.GAMMA:
        for sign in (-1, 1):
            c, r, e = b.chord(g, sign)
            np.testing.assert_allclose(e @ eta @ e.T, eta, atol=1e-12)
            t = b.M / (cosh(b.S) - g * sinh(b.S))
            np.testing.assert_allclose(
                c + r * e[0], [t, sign * t * sqrt(g * g - 1) * sinh(b.S), 0, 0]
            )
            np.testing.assert_allclose(c - r * e[0], [b.M, 0, 0, 0], atol=1e-13)
    with pytest.raises(ValueError):
        b.chord(5 / 4, 1, m=0.25)


@pytest.mark.parametrize("s", [0.16, 0.43, b.S])
def test_finite_waves_on_each_chord(s):
    j = 4
    bank = b.detector(j)
    unit = b.dial.scalar.counts(j)
    for g in (1, 1.1, 7 / 6, 5 / 4):
        d = cosh(s) - g * sinh(s)
        r2 = b.M**2 * (cosh(s) - 1) / (2 * d)
        boost = (1 - d) ** 2 / (2 * (cosh(s) - 1) * d)
        for sign in (-1, 1):
            measured = b.channels(b.chord(g, sign, lookback=s), bank)
            scale = r2**2 * (4 * boost - 1) / 3
            np.testing.assert_allclose(
                [measured[0], measured[1:].sum()],
                scale * np.array([unit["clock_only"], unit["three_gradients"]]),
                rtol=2e-9,
            )


def test_three_frames_at_multiple_resolutions():
    record = json.loads(b.OUT.read_bytes())
    for row in record["trials"]:
        q = b.experiment(row["level"])
        for name, item in row.items():
            np.testing.assert_allclose(q[name], item, rtol=2e-9, atol=2e-13)
        g = np.array(b.GAMMA)
        assert q["max_delay"] < 1
        np.testing.assert_allclose(q["ratios"], [1, 352 / 81, 1184 / 125], rtol=1e-10)
        assert q["minimum_uniform_error"] == pytest.approx(21193 / 20250)
        assert q["minimum_error_rest_fixed"] == pytest.approx(21193 / 16625)
        # A tilted metric with a nonzero odd part must pass after sign reversal.
        u = np.sqrt(g * g - 1)
        plus = 1.5 * g * g - 4 * g * u + 0.7 * u * u
        minus = 1.5 * g * g + 4 * g * u + 0.7 * u * u
        assert abs(np.dot(plus + minus, [29, -81, 52])) < 1e-12
