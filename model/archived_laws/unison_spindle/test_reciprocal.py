"""Read the transverse impulse with the other loop and seam conventions."""
from math import factorial

import numpy as np
import pytest

from ..unison_loom import balance, surface
from . import paired, reciprocal, spacing, thermal
from .clock import HERE
from .test_partner import routes
from .test_thermal import MANIFEST, compare, saved


def test_faithful():
    # Work at ordinary rate to test both roots without subtractive cancellation.
    for theta in [.17, .3, .57]:
        u = paired.RATES['ordinary']
        z = theta/(2*u)
        c = 1/np.tanh(z)
        s = 1/np.sinh(z)
        for g in [0., np.exp(-z), 1/np.cosh(z)]:
            yy = np.array([1., -g])
            v = yy@np.array([[c,s],[s,c]])@yy/6
            a = yy@np.diag([1.,-1.])@yy/6
            if g == np.exp(-z):
                assert v == pytest.approx(a)
                assert v < c*a
            else:
                assert v == pytest.approx(c*a)
                if g:
                    assert (a,v) == pytest.approx(reciprocal.faithful(theta, u))
    for label, u in paired.RATES.items():
        theta = .3
        a, v = reciprocal.faithful(theta, u)
        assert 0 < a < v
        assert 2*u*np.arctanh(a/v) == pytest.approx(theta)
        # A source applied to the left member and the same source applied to
        # the accessible combination have different response coefficients.
        assert 6*a == pytest.approx((v*6)**2, rel=1.e-12, abs=1.e-40)


@pytest.mark.parametrize('key', MANIFEST)
def test_gain(key):
    info, tape, signs, _ = spacing.receive(HERE/'records'/key)
    frame = surface.frame(info)
    _, path = routes(info, frame)
    flux = balance.observations(info, tape, signs)[2]
    row = saved('reciprocal')['histories'][key]
    difference = (2*tape['close']-tape['lo']-tape['hi'])/2
    magnetic = (.4*tape['rate'][:, :, 1]-.6*tape['rate'][:, :, 3])*frame['sgn']
    acc = np.zeros(path.shape[:2])
    for band, r in zip(thermal.BANDS, row['bands'], strict=True):
        # Compute the statistic on original seam and loop reports without
        # first making angular output time series.
        k = frame['k'][band][0]
        p = frame['P'][:, band]
        v = frame['V'][:, band]
        norm = 6+13/75*k*k*(v[:, 0]@v[:, 0])
        w = flux@p/norm
        score = np.sum((w@p.T)*difference) + (k/3)*np.sum((w@v.T)*magnetic)
        assert score == pytest.approx(r['score'], abs=1.e-9)
        assert np.sum((w@p.T)*flux) == pytest.approx(r['precision'])
        assert np.sum(w**2)*(k/2)**2/(3*frame['alpha'][band][0]) == pytest.approx(r['pointer'])
        acc += abs((path[:, :, band]@w[:, :, None]).squeeze(-1))
    assert np.sum(acc**2)*25/144 == pytest.approx(row['hand'])


def test_comparison():
    data = reciprocal.report()
    compare(data, saved('reciprocal'))
    for row in data['bands'].values():
        cap = row['action_ratio_upper']
        n = row['modes']
        assert (1.5*row['radius_sq']/cap)**n/factorial(n) == pytest.approx(reciprocal.BALL)
    pooled = data['transfer']['all']
    assert pooled['lower'] > .66 > .55 > pooled['ball_upper']['2']
    assert pooled['ball_upper']['3'] > pooled['lower']
    assert abs(pooled['native_z']) < 1
    assert pooled['predictions']['ordinary']['upper_tail'] < 6.e-8
    assert data['disturbance']['rates']['F30']['total'] < .0241
    assert data['disturbance']['rates']['F60']['total'] < 1.4e-5
    for name, u in paired.RATES.items():
        q = data['powers'][name]
        assert q >= (1+2*u/.17)**2
        for row in data['bands'].values():
            a, v = reciprocal.single(row['angle'], u)
            assert 6*q*a == pytest.approx(1.)
            assert 2*u*np.arctanh(a/v) == pytest.approx(row['angle'])
        assert (data['reciprocal_disturbance']['rates'][name]['total'] <=
                data['disturbance']['rates'][name]['total'])
