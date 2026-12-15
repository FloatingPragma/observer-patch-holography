"""Audit the order of the response, the echo ratios and curved plane controls."""

import json
from math import acosh, log, pi

import numpy as np
import pytest

from . import echo_rank as e


def test_sign_records_and_predictions():
    report = e.replay()
    assert report["measured_echo"] is None
    saved = json.loads(e.rays.OUT.read_bytes())["rows"]
    live = e.rays.report()
    assert live["manifest_sha256"] == report["manifest_sha256"]
    for pair, row in report["pairs"].items():
        assert row["minimum"] > .018
        for trial in ("x", "y", "z", "twin", "shift"):
            a = live["rows"][trial]
            np.testing.assert_allclose(a["pairs"][pair]["signs"],
                                       saved[trial]["pairs"][pair]["signs"], atol=1e-12, rtol=0)
            if trial in ("twin", "shift"):
                test = row["checks"][trial]
                assert test["residual"] < 1e-12
                np.testing.assert_allclose(test["prediction"], a["sign24"], atol=1e-12, rtol=0)
        expected = np.full((7, 7), acosh(25/16))
        expected[0, :] = expected[:, 0] = log(2)
        for i in (1, 3, 5):
            expected[i, i+1] = expected[i+1, i] = 2*log(2)
        np.fill_diagonal(expected, 0)
        np.testing.assert_allclose(row["forecast"], expected, atol=1e-12, rtol=0)
        assert row["synthetic"]["excludes_plane"]


def test_clock_scales_noise_and_missing_returns():
    d = e.replay()["pairs"]["02"]["forecast"]
    rng = np.random.default_rng(413)
    for _ in range(50):
        t = 2*d*np.exp(rng.uniform(-7, 7, (7, 1)))
        observed = t*(1+rng.choice([-.002, .002], t.shape))
        assert e.plane_test(observed, .002)["excludes_plane"]
    assert not e.plane_test(d, .02)["excludes_plane"]
    t = d.copy()
    t[2, 4] *= .8
    with pytest.raises(ValueError, match="Incompatible"):
        e.plane_test(t, .002)
    for value in (0., np.nan, np.inf, -.3):
        t[2, 4] = value
        with pytest.raises(ValueError, match="every"):
            e.plane_test(t, .002)


def test_two_dimensional_rings_and_three_axis_obstruction():
    # Order the opposite posts next to one another in the index, not on the circle.
    theta = pi*np.array([0, 3, 1, 4, 2, 5])/3
    h = abs(np.sin((theta[:, None]-theta[None, :])/2))
    t = np.ones((7, 7))
    t[0, 0] = 0.
    for r in (.1, 1., 2., 4., 10.):
        for fn, inverse in ((np.sinh, np.arcsinh), (np.sin, np.arcsin),
                            (np.asarray, np.asarray)):
            if fn == np.sin and r >= pi:
                continue
            t[1:, 1:] = 2*inverse(h*fn(r))/r
            assert not e.plane_test(t, .002)["excludes_plane"]

    # Worst endpoint ratios for any negative curvature surviving the long chord.
    limit = log(2)/.19
    assert limit < 3.65
    assert (.76/.70)*np.exp(.06*limit) < 1.36 < np.sqrt(3)
