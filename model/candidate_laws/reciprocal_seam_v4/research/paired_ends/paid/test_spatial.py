"""Check the travelling ruler independently and break the proposed calibration."""

from math import pi

import numpy as np
import pytest

from .. import guide
from . import read, spatial as s


def test_independent_colour_path():
    # One period of A pairs. Work directly in the site basis.
    wait = 256
    length = 8*wait
    q = 2*pi/length
    pulse = np.array([[1-1j, 1+1j], [1+1j, 1-1j]])/2

    def signal(k):
        start = np.eye(2)[:, :, None]*np.exp(1j*k*np.arange(length))/np.sqrt(length)
        waves = start.copy()
        for _ in range(wait//2):
            waves = pulse @ waves
            waves[:, 1] = np.roll(waves[:, 1], 1, axis=-1)
            waves = pulse @ waves
            waves[:, 1] = np.roll(waves[:, 1], -1, axis=-1)
        return waves * np.exp(-1j*k*np.arange(length))

    cosine = np.vdot(signal(pi), signal(pi-q)).real/2
    assert abs((1+cosine)/2-s.colour(q, wait//2)) < 1e-12
    assert abs(np.arccos(cosine)-wait*s.SLOPE*np.sin(q)) < wait*q**3


def test_independent_outlet_and_swap():
    # Double occupation is certain after a balanced turn on two occupied ports.
    pair = np.array([0., 1.])
    np.testing.assert_allclose(s.coincidence(pair), np.diag(pair), atol=1e-14)
    np.testing.assert_allclose(s.exchange(pair, graded=True), np.diag(pair))
    assert not np.any(s.exchange(pair, graded=False))
    mixed = np.array([.17, .81])
    expected = mixed[:, None]*mixed[None, :]
    np.testing.assert_allclose(s.coincidence(mixed), expected)
    np.testing.assert_allclose(s.exchange(mixed, graded=True), expected)


def test_rest_is_unchanged():
    for n in (8, 16):
        for side in (-1, 1):
            k = (0., 0., 0.)
            h = s.spatial(n, k, s.SLOPE)
            u = s.ports(n, side)
            np.testing.assert_array_equal(h, guide.matrix(n))
            value = guide.modes(n)[2][0][0]
            np.testing.assert_allclose(u @ h, side*float(value)*u, atol=1e-14)


def test_travelling_reference_and_delivered_charge():
    reports, counts = s.replay()
    assert len(reports) == len(counts) == 8
    for report, row in zip(reports, counts, strict=True):
        n = row["n"]
        same = row["law"] == "colour"
        assert report["consistent"] == same
        assert report["passed"] == [same]*3
        assert report["joint_agrees"] == report["swap_minus_agrees"] == same
        assert not report["plain_minus_agrees"]
        assert read.intersects(report["debit"], report["phase"])
        assert report["charge"][0] < -3*row["side"] < report["charge"][1]
        q = pi/(4*2**n)
        assert report["colour"][0] < 2**n*s.SLOPE*np.sin(q) < report["colour"][1]
        assert len(report["bills"]) == 6
        for bill in report["bills"]:
            assert bill["swap"] > 0
            if bill["ticks"] < 3:
                assert abs(2*bill["split"]-bill["swap"]) < 1e-12
                assert len(bill["exit"]) == 4
                assert np.isfinite(bill["exit"]).all()
        if n == 8:
            assert report["hits"] == (8 if same else 6)
            assert np.max(report["allowance"]) < .017
        else:
            assert "hits" not in report
    with pytest.raises(read.Unresolved):
        s.ruler([100, 50], 256)
    with pytest.raises(ValueError):
        s.further(dict(counts[0], joint=counts[0]["joint"][:1]), reports[0])
