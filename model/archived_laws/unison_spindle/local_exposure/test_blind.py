"""Tests of the hidden-count comparison. No simulation data are used."""

from math import exp, fsum, log, sqrt

import numpy as np
import pytest
from scipy.special import roots_hermitenorm

from . import blind, ratio


def integral(a, b, sd, coefficient, t, u):
    # Independent quadrature over one electric and one force coordinate.
    z, w = roots_hermitenorm(72)
    x, j = (a+z)[:, None], coefficient*(b+sd*z)[None, :]
    density = np.exp(t*x*j-u*(x**2+j**2))
    return sqrt(1+2*u)*(w@density@w)/(2*np.pi)


@pytest.mark.parametrize('r', [.125, 1., 4.])
@pytest.mark.parametrize('sigma', [(1., 1.), (.1, .9), (.65, .25)])
def test_valid_when_force_noise_unknown(r, sigma):
    b = [.61, -.83]
    a = [-.7*r*b[0], -.7*b[1]]
    first, second = 1/max(1., r), -min(1., r)
    for t, u in zip(blind.T, blind.U, strict=True):
        expected = (integral(a[0], b[1], sigma[1], first, t, u)
                    * integral(a[1], b[0], sigma[0], second, t, u))
        assert 0 < expected <= 1+1.e-11
        if sigma == (1., 1.) and r == 1:
            assert expected == pytest.approx(1., abs=1.e-11)


def explicit(x, y, r):
    terms = []
    for t in blind.T:
        u = (sqrt(1+4*t*t)-1)/4
        transformed = np.column_stack([y[:, 1], -r*y[:, 0]])/max(1., r)
        factors = np.log(1+2*u)+t*(x*transformed).sum(1)-u*((x*x+transformed**2).sum(1))
        terms.append(exp(fsum(factors)))
    return log(fsum(terms)/len(terms))


def test_products_and_reversal():
    x = np.tile([5., 1.], (128, 1))
    y = np.tile([2., 2.], (128, 1))
    forward = blind.Evidence(x, y)
    reverse = blind.Evidence(x[:, ::-1], y[:, ::-1])
    first, last = forward.read(), reverse.read()
    assert first['decision'] == 'earlier' and last['decision'] == 'later'
    assert first['log_equal'] == pytest.approx(last['log_equal'])
    for r in np.r_[0., .125, np.linspace(1., 10., 50)]:
        a, b, c = forward.coefficients(r > 1)
        z = r if r <= 1 else 1/r
        value = explicit(x, y, r)
        assert blind.average(a+b*z+c*z*z) == pytest.approx(value, abs=1.e-10)
        if value <= ratio.LIMIT:
            assert any(lo <= r and (hi is None or r <= hi) for lo, hi in first['cover'])


def test_quiet_force_and_detector_noise():
    # A zero-error record in *both* columns is itself surprising when
    # the electric noise has unit variance. Empty covers must stay empty.
    silent = np.zeros((128, 2))
    assert blind.Evidence(silent, silent).read()['decision'] == 'empty'
    nominal = np.ones_like(silent)
    tied = blind.Evidence(nominal, silent).read()
    assert tied['decision'] == 'unresolved'
    assert tied['cover'] == [[0., None]]


def test_reject_incomplete_or_damaged_records():
    with pytest.raises(ValueError):
        blind.infer(np.zeros((1, 2, 1, 3)), np.eye(3)[None])
    with pytest.raises(ValueError):
        blind.Evidence(np.zeros((3, 2)), np.full((3, 2), np.nan))
