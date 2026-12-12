"""Can the first three speed and work readings share a rest scale?

This inversion never reads the pulse strength. The final datum is held out
of the fit. All inputs are calculated probabilities on the three-site guide.
"""
from fractions import Fraction as F
from math import sqrt

from sympy import symbols, diff, cancel

from model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance import impulse


def shape(k, r):
    return (2*r + k)/(r + k)**2


def predict(first, second, k):
    x, u = first
    y, v = second
    ratio = (u*u/x)/(v*v/y)
    if not (0 < x < y and 1 < ratio < y/x):
        raise ValueError("No positive finite shell fit")
    # shape(x,r)/shape(y,r) decreases from y/x to 1.
    lo, hi = 0., y
    while shape(x,hi)/shape(y,hi) > ratio:
        hi *= 2
    for _ in range(80):
        mid = (lo+hi)/2
        if shape(x,mid)/shape(y,mid) > ratio:
            lo = mid
        else:
            hi = mid
    c2 = (u*u/x)/shape(x,hi)
    return hi, sqrt(c2*k*shape(k,hi))


def test_curvature_and_detector():
    x, r = symbols('x r', positive=True)
    g = shape(x,r)
    assert cancel(diff(g,x,2)-2*(x+4*r)/(x+r)**4) == 0
    assert cancel(diff(diff(g,r)/g,x)-2*(1/(x+r)**2-1/(x+2*r)**2)) == 0
    for mass, speed in [(1,2), (0.125,0.75)]:
        def sample(k):
            return k, speed*sqrt(k*shape(k,mass))
        m, v = predict(sample(.1), sample(.3), .4)
        assert abs(m-mass) < 1e-12 and abs(v-sample(.4)[1]) < 1e-12


def test_any_impulses():
    # Use fresh detector means, before rounding for the JSON receipt.
    for trial, w in zip(impulse.acquire()['preparations'], (F(10,31), F(74,1183)), strict=True):
        rows = trial['arms']['stationary']['readings']
        for sign in (1,-1):
            pairs = [(rows[str(sign*n)]['increment'], abs(rows[str(sign*n)]['current']))
                     for n in (1,2,3)]
            assert all(abs(v*v/k-(2*w-k)) < 2e-13 for k,v in pairs)
            k, observed = pairs[2]
            r, held = predict(*pairs[:2],k)
            assert 2.14561 < r/w < 2.14562
            assert 1.08248 < held/observed < 1.08249
