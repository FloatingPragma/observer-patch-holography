"""Check the recoil bounds, clock transfers, and phase-only control."""

from math import sqrt

import numpy as np
import pytest

from ..joint_price import bath
from . import bands, response, tags


def test_price_and_swap_records_predict_two_bands():
    result = response.compare()
    for row in result["contacts"]:
        assert row["low"] > 8e-6 and row["high"] > .55
        assert row["inverse"][0]*row["mean_floor"] > 1.005
        assert row["lowest_ceiling"] < 1.28
    with pytest.raises(ValueError):
        response.infer(1/1.5, 1.5, 1.5**2, .04)


def test_weight_bounds_at_both_rates_and_both_charged_contacts():
    result = bands.compare()
    for k, row in enumerate(result["results"]):
        assert row["bias"] < 8e-9 and row["low"] > .00039
        assert row["high"] > (3e-6 if k % 2 else 2e-6)
        assert row["elastic"] < 3e-13
        assert row["gap"] > .029


def test_three_tags_with_reciprocal_clock_control():
    result = tags.compare()
    for panel, expected in zip(result["panels"], ("-2/135", "2/81"), strict=True):
        assert panel["tag"] == expected
        assert panel["clocks"]["half"] == panel["rate_control"]["half"] == "6"
        assert panel["clocks"]["ratio"] == "2/3"
        assert panel["rate_control"]["ratio"] == "7/10"
        assert max(r["error"] for r in panel["runs"]) < 1e-12
        for start in (0, 3):
            a, b, c = [r["unsigned"] for r in panel["runs"][start:start+3]]
            assert abs(a-c) > .4 and abs(2*b-a-c) < 1e-13


def test_alias_safety_and_dense_one_mode_control():
    # A high energy can fold below the cutoff. The one-sided high test
    # cannot count a truly low energy as a high response.
    n = 20
    b = np.diag(np.sqrt(np.arange(1, n)), 1)
    eye = np.eye(n)
    sign = np.repeat([1., -1.], n)
    for rate in (bath.G, bath.G/2):
        for delta in (0., .13):
            h = rate*np.kron([[1, -1], [-1, 1]], eye)
            for i, t in enumerate((-delta, delta)):
                sl = slice(i*n, (i+1)*n)
                u = b+t*eye
                h[sl, sl] += .86*u.T @ u
            e, q = np.linalg.eigh(h)
            w = abs(q.T @ (sign*q[:, 0]))**2
            f = e-e[0]
            m1 = w @ f
            m2 = w @ f**2
            assert abs(m2-4*rate**2) < 1e-11
            assert abs(m1-4*rate*(q[:n, 0] @ q[n:, 0])) < 1e-11
            if not delta:
                assert abs(w @ (f-2*rate)**2) < 1e-13
                assert (w[f < bands.LOW].sum() if rate == bath.G else w[f > bands.HIGH].sum()) < 1e-13
            else:
                assert w[f < bands.LOW].sum() > 0 and w[f > bands.HIGH].sum() > 0
            pole = 2*rate
            low = (1-f/bands.LOW)*(4*(pole-f)/pole/(2+f)**2)**2
            assert np.all(low <= (f <= bands.LOW)+1e-12)
            c, d = np.cos(f), np.cos(bands.HIGH)
            high = (d-c)/(1+d)*((c-np.cos(pole))/(1+abs(np.cos(pole)))*((1-c)/2)**2)**2
            assert np.all(high <= (f >= bands.HIGH)+1e-12)
            assert abs(sqrt(m2)-pole) < 1e-11
