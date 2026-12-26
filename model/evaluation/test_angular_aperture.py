"""A necessary aperture bound for fixed packet powers. No fitted detector."""

from fractions import Fraction as F
from math import comb


def test_uniform_aperture():
    # sin(theta/2)^2 <= (pi/360)^2 for theta at most a degree.
    y = F(".544")
    assert 84*85*(F("3.142")/360)**2 < y
    assert 1-y+(1-F(2, 41*42))*y*y/4-y**3/36 > F(".525")
    # Independent finite lower bounds from the binomial series at all degrees.
    for degree in range(8, 85):
        x = y/(degree*(degree+1))
        terms = [comb(degree, k)*comb(degree+k, k)*x**k for k in range(4)]
        assert all(0 < right < left for left, right in zip(terms, terms[1:]))
        assert 1-terms[1] > 0
        if degree >= 41:
            assert 1-terms[1]+terms[2]-terms[3] > F(".525")


def test_two_band_discrepancy():
    # foreground_tests.js at ae03ee8, earth.powers and earth.covariance.
    x, y = F("1.4696e-7"), F("1.3223e-7")
    vx, vy = F("1.7878227531263717e-16"), F("4.932925087760139e-17")
    xy = F("-4.891243337247723e-19")
    assert vx*vy > xy*xy
    # Lower roundings of byLevel[202].predictedRatios[1] and [8].sampleRatios[1].
    for raw, lower, upper in (("4.684", "3.075", "3.085"), ("4.8624", "3.355", "3.365")):
        r = F(raw)*F(".525")**2
        diff = r*x-y
        variance = r*r*vx-2*r*xy+vy
        assert diff > 0
        assert F(lower)**2*variance < diff*diff < F(upper)**2*variance
        # Giving even the outer tail a multiplier of -1 cannot suffice at 5.6%.
        gain = F(".525")-F("1.525")*F(".056")
        assert gain > 0 and F(raw)*gain*gain*x > y
