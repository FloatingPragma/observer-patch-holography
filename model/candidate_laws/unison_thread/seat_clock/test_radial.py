"""Verify central clocks independently of the placement search."""

from fractions import Fraction
import numpy as np
import pytest

from ..reading_check import check_readings
from . import clock, motion, radial, slack
from .test_clock import load


@pytest.mark.parametrize("key", clock.FILES)
def test_predictions(key):
    expected = load("radial")[key]
    actual = radial.calculate(key)
    for r in (expected, actual):
        assert r.pop("max_error") <= clock.PAD
        assert r["radial"]["observed_log_ratio"] > clock.LIMIT
        assert r["transverse"]["observed_log_ratio"] > clock.LIMIT
    check_readings(actual, expected)


def test_placement_and_price():
    report = slack.verify()
    check_readings(report, load("slack"))
    for key, r in report.items():
        assert 1 < r["lower"] < r["upper"] < r["stationary_lower"]
        assert r["upper"] - r["lower"] < 0.00025
        assert r["legs"] == load("radial")[key]["legs"]
    # Exact rational lower checks, independent of the nonlinear solver.
    # Duration i forces u + d^2 v >= 2 i d for any d.
    x = Fraction("1.40296855")
    d = Fraction("0.86119")
    assert (
        2
        + 2 * x
        + Fraction(1, 4) * (5 + 2 * x)
        + (d * d - Fraction(1, 4)) * (3 + 2 * x)
        < 1 + 10 * d
    )
    x = Fraction("2.24341649")
    assert (2 + 2 * x) * (8 + 2 * x) < 81


@pytest.mark.parametrize("key", clock.FILES)
def test_spacetime_form_and_null_controls(key):
    # Use coordinate time and signed distance instead of products in null coordinates.
    q = slack.SCALE
    w = slack.WIDTH[key]
    count = 0
    with np.load(slack.FILE) as f:
        for i, x in enumerate(slack.tracks(key)):
            t, j, p, b = x.T
            name = key + "_" + str(i)
            u, v = f[name] if name in f else slack.direct(x)
            a, r = u + v, v - u
            assert (r >= 0).all() and (r[j == 0] == 0).all()
            assert ((a[j == 0]) == 2 * q * t[j == 0]).all()
            assert (np.diff(a) > 0).all()
            assert ((np.diff(a) ** 2 - np.diff(r) ** 2) >= 4 * q * q).all()
            assert (abs(a - r - q * (2 * p + 1)) <= q + 2 * w).all()
            assert (abs(a + r - q * (2 * b - 1)) <= q + 2 * w).all()
            h = int(slack.parked(x) * q)
            if h:
                assert not slack.check(x, slack.direct(x), h - 1)
            if h > w:
                count += 1
                assert name in f
            bad = np.stack([u, v])
            bad[:, 1] = bad[:, 0]
            assert not slack.check(x, bad, w)
    assert count == load("slack")[key]["needs_motion"]
    outcomes = motion.read(key)
    assert outcomes == load("motion")[key]
    assert outcomes[0]["outward"] and outcomes[0]["inward"]
    assert not outcomes[1]["outward"] and not outcomes[1]["inward"]


def test_recorded_triple_has_a_strict_radius_peak():
    [[a, b, c]] = load("motion")["1963001"][0]["signed_peaks"]
    assert [a[-1], b[-1], c[-1]] == [-1] * 3
    assert b[2] - a[2] + 1 + 3 == b[0] - a[0] == 9
    assert c[3] - b[3] + 1 + 3 == c[0] - b[0] == 14
