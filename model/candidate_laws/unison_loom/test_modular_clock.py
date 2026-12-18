"""Tests for the finite modular action and the label obstruction."""
import json

import numpy as np
import pytest

from ..chime import ports
from . import modular_clock as m
from . import reader


def test_noncommutative_reference_on_actual_links():
    info,tape,hands,_ = m.cf.receive(m.HERE/'records'/'L1-7092')
    links = reader.replay(info,tape,hands,report=True)['U']
    unit = m.unitary(.53/m.GAP)
    assert np.max(abs(links@unit-unit@links)) < 1.e-11
    assert np.max(abs(ports.H@unit-unit@ports.H)) < 1.e-12
    # Check all matrix units, including the inter-block coherences.
    test = np.eye(25).reshape(25,5,5)
    before = reader.adjoint(unit)@test@unit
    expected = np.diag([1]*3+[np.exp(-.53j)]*2)
    np.testing.assert_allclose(before,reader.adjoint(expected)@test@expected,atol=1.e-13)
    alias = m.unitary((.53+m.TAU)/np.log(7),odds=7.)
    np.testing.assert_allclose(before,reader.adjoint(alias)@test@alias,atol=1.e-13)
    assert np.max(abs(before-test)) > .4
    # A direct sum observable sees no tick.
    np.testing.assert_allclose(before[0],test[0],atol=1.e-13)


def test_mobius_and_optical_envelope():
    u,v,T = 7,12,165
    left,right = m.limits(u,v,T)
    for offset,rate in [(0.,1.),(-5.,4.2)]:
        at = lambda k: offset+rate*k
        a,b = at(-2),at(200)
        f = lambda k: (at(k)-a)/(b-at(k))
        assert 0 < np.log(f(v)/f(u)) < left+right
        cross = lambda x,y,z,w: (z-x)*(w-y)/((y-x)*(w-z))
        assert cross(*[f(k) for k in range(7,11)]) == pytest.approx(4.)
        q = np.exp(-m.TAU*.53/m.GAP)
        t = [(a+b*q**k)/(1+q**k) for k in range(4)]
        assert cross(*t) == pytest.approx(2+q+1/q)
    with pytest.raises(ValueError):
        m.limits(1,7,T)
    book = json.loads((m.HERE/'manifest.json').read_bytes())
    d = m.cf.observations('L1-7092',book)
    width = np.linspace(0,6,len(d))
    high = m.envelope(d,width)
    grid = m.observed(d,width[None,:]*np.linspace(-1,1,1001)[:,None])
    assert np.max(grid-high) < 1.e-14
    assert np.max(high-grid.max(axis=0)) < 1.e-5


def test_single_history_and_four_events():
    book = json.loads((m.HERE/'manifest.json').read_bytes())
    saved = json.loads((m.HERE/'modular_clock.json').read_bytes())
    key = 'L2-6093'
    d = m.cf.observations(key,book)
    p = m.audit_panel(d,key,book,saved['L1']['best']['phase'])
    s = saved['panels'][key]
    assert p['active_sha256'] == s['active_sha256']
    assert p['first'] == s['first']
    assert p['four_trigger_origins'] == 35
    assert p['home0_bounds']['gain_interval'] == pytest.approx(s['home0_bounds']['gain_interval'],abs=1.e-6)
    span = next(x for x in p['home0'] if x['start']==7)
    assert span['end']==12 and span['plus'] and span['read_at']==64
    assert span['probability'] == pytest.approx(.71200863,abs=1.e-6)
    assert span['max_affine_current_gap'] == pytest.approx(.10158747,abs=1.e-7)
    assert saved['pooled']['gain_interval'] > 250
    assert saved['quartets']['gain_interval'] > 8
    assert abs(saved['pooled']['exponential_gain']) < 1.e-8
    assert saved['stayed']['gain_interval'] < 0


def test_four_gains_cancel():
    saved = json.loads((m.HERE/'modular_clock.json').read_bytes())
    ref = saved['L1']['best']
    x = ref['delay_ratio']**np.arange(4)
    t = (3-2*x)/(1+x)
    gains = np.array([.2,7.,.14,1.6])
    def pair(i,j):
        return -gains[i]*gains[j]/(t[j]-t[i])**2
    ratio = np.sqrt(pair(0,2)*pair(1,3)/(pair(0,1)*pair(2,3)))
    assert ratio == pytest.approx(ref['central_lag_ratio'])
    assert ratio*ref['cross_ratio'] == pytest.approx(1.)
