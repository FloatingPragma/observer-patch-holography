"""Independent checks of the payment, local oscillator test and support bound."""

from fractions import Fraction as F
import json
from math import exp, isclose, sqrt

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.advance import (
    measure as m,
)


def test_signed_opening_and_equal_launch_cost():
    data = json.loads(m.OUT.read_bytes())
    assert m.run() == data
    for trial in data["trials"]:
        sign = trial["sign"]
        a = F(trial["stay"][0])
        assert a == -F(3, 2) + sign
        assert [F(x)-F(y) for x, y in zip(trial["move"], trial["stay"])] == [
            3, F(8, 3), F(20, 9)
        ]
        # Only the opening link changes. Count both coins on either outcome.
        bill = ((a+3)**2-a*a)/36
        assert F(trial["incoming_work"]) == F(19, 72) + sign**2*F(1, 6)
        assert F(trial["mean_work_change"]) == bill/2
        assert F(trial["mean_moment_change"]) == bill/4
    assert m.support_bound(m.OVERLAP, 1e-6) <= data["support_test"]["max_distance"]


def test_oscillator_from_three_seam_samples():
    # Derive the first three rows from the signed face step.
    u = sp.Matrix([[1, 0]])
    step = sp.Matrix([[1, 1], [-6, 3]])/3
    gram = sp.Matrix([[6, -1], [-1, 1]])
    columns = [(u*step**i).T*(u*step**i) for i in range(3)]
    assert sum((w*c for w,c in zip(m.WEIGHTS, columns)), sp.zeros(2)) == gram
    assert step.T*gram*step == gram
    assert sp.Matrix.hstack(*(c.reshape(4, 1) for c in columns)).rank() == 3
    # Kappa = 18, so [u,B] = 18i. Ground covariance saturates uncertainty.
    cov = 9*sp.sqrt(5)*gram.inv()
    assert cov.det() == 81 and (gram*cov).trace()/36 == sp.sqrt(5)/2
    assert isclose(float(cov[0, 0]), 9*m.GAP/5)
    # One extra quantum changes no first moment of a displaced number state.
    assert sum(m.WEIGHTS)*3*cov[0, 0]/(36*sp.sqrt(5)) - sp.Rational(1, 2) == 1


def test_support_controls():
    # A passive splitter diverts a coherent signal to a fresh vacuum record.
    # Retain the same half-probabilities and then make the usual branch write.
    amplitude2 = 1/(6*sqrt(5))
    gamma = exp(-2*amplitude2)
    assert m.support_bound(gamma, 0) == 0
    for t in [0, .5, .99, .999, 1]:
        field = exp(-2*t*t*amplitude2)
        bank = exp(-2*(1-t*t)*amplitude2)
        assert isclose(field*bank, gamma)
        residual = (1-t)**2 * amplitude2
        distance = sqrt(1-bank**2)
        assert distance <= m.support_bound(gamma, residual)
        if t == .5:
            assert distance > 1/6 and residual > .01


def test_auxiliary_sign_can_pay_without_field_noise():
    # Two orthogonal preparation labels allow orthogonal records of payment
    # without changing either output field. Test mean work, not spectral exchange.
    for trial in m.run()["trials"]:
        start = F(1, 6)
        after = [start, start - trial["sign"]*F(1, 6)]
        assert min(after) >= 0
        payment = sum(after)/2 - start
        assert payment + F(trial["mean_work_change"]) == 0
        assert payment/2 + F(trial["mean_moment_change"]) == 0
