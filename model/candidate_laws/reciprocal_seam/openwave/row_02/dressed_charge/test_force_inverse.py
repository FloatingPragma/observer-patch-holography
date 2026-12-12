"""Direct propagation, charged cuts and low-order checks on the signed drift."""

from fractions import Fraction as F

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    alternating_source as source, force_inverse as guide,
)

X = np.arange(-4, 5)
GAMMA = (-1)**np.arange(9)
A = np.eye(9, k=1, dtype=int) + np.eye(9, k=-1, dtype=int)
Q = np.array(guide.Q)


def direct(m, force=1/6):
    h = -A/2 + np.diag(m*GAMMA+force*X)
    return X @ abs(expm(-7j*h) @ Q)**2/5


def test_exact_low_order_drift():
    # The first nonzero linear response comes from the third energy moment.
    for mass in (F(1, 24), F(-7, 81), F(0)):
        k = -F(1, 2)*A.astype(object)
        h = k+np.diag(mass*GAMMA.astype(object))
        r = h-mass*np.eye(9, dtype=object)
        q = X*Q
        assert q @ r @ r @ r @ q / 5 == -F(8, 5)*mass
        for force in (F(1, 6), F(-1, 6), F(3, 10)):
            g = h+np.diag(force*X.astype(object))
            derivative = np.diag(X.astype(object))
            for n in range(1, 5):
                derivative = g @ derivative - derivative @ g
                moment = Q @ derivative @ Q / 5
                assert moment == (0 if n < 4 else -F(16, 5)*force*mass)


def test_one_third_shift_of_registered_cuts():
    _, prefix, squares = source.verify(*source.terminated())
    for direction in (1, -1):
        field = np.array(prefix)[None, :] - 3*(np.arange(9)[:, None] <= np.arange(8))
        shifted = np.array(squares) + ((field+direction)**2-field**2).sum(axis=1)
        h = (np.diag(A.sum(axis=1))-A)/2 + np.diag(shifted/36)
        value = X @ abs(expm(-7j*h) @ Q)**2/5
        assert abs(value - direct(1/24, direction/6)) < 1e-12
        assert abs(value + direction*.335980750510593) < 1e-12
        lo, hi = guide.invert(direction*value, 0)
        assert lo < 1/24 < hi and hi-lo < .000011


def test_off_grid_and_inverse_error():
    info = guide.certificate()
    assert info["derivative"] == [-8.4, -6.5]
    assert info["interpolation_error"] < .000042
    for m in (-.125, -.111, -.07424, -.0311, 0., .00882, .047, .052, .099, .125):
        mean = direct(m)
        assert abs(guide.response(m)-mean) <= info["interpolation_error"]
        assert abs(mean+direct(-m)) < 1e-12
        for offset in (-.021, 0, .021):
            lo, hi = guide.invert(mean+offset, abs(offset))
            assert -.125 <= lo <= m <= hi <= .125
            assert hi-lo <= 2*(abs(offset)+info["interpolation_error"])/6.5


def test_limits_and_nonuniqueness():
    assert guide.invert(0, 1) == (-.125, .125)
    for mean, error in ((1.1, .01), (0, -1), (np.nan, 0), (0, np.inf)):
        with pytest.raises(ValueError):
            guide.invert(mean, error)
    with pytest.raises(ValueError):
        guide.response(.126)
    # A distant second root exists by continuity. The sign of a drift alone
    # cannot justify transferring this inverse to an unrestricted mass range.
    assert direct(4) < direct(1/24) < direct(8)
