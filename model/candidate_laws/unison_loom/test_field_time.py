"""Check the two independent instruments and the outside-cone control."""
import json

import numpy as np
import pytest

from . import step, cone, clock_fit
from .law import HERE


def test_no_link_evolution(monkeypatch):
    book = json.loads((HERE/'manifest.json').read_bytes())
    key = 'L2-7093'
    native = clock_fit.observations(key,book)
    def forbidden(*args,**kwargs):
        raise AssertionError('unexpected link evolution')
    for f in ['drift','loops_and_gradient','replay']:
        monkeypatch.setattr(clock_fit.reader,f,forbidden)
    independent = clock_fit.observations(key,book,independent=True)
    ref = native[(native['write']==1)|native['stay']]
    np.testing.assert_array_equal(independent,ref)


def test_interval_and_variance():
    raw = json.loads((HERE/'step.json').read_bytes())
    for key in ['L1','L2','shorter']:
        for row in raw[key]['fields'].values():
            a,b,v,u = row['products']
            assert v>0 and u>0
            if row['interval'] is not None:
                for h in row['interval']:
                    assert (a-h*b)**2/(v+h*h*u)==pytest.approx(step.norm.isf(step.ERROR/2)**2)
    book = json.loads((HERE/'manifest.json').read_bytes())
    products = [step.trial(f'L2-{s}',book) for l,s in step.BOOKINGS if l==2]
    for name,r in raw['L2']['fields'].items():
        np.testing.assert_allclose(sum(p[name] for p in products),r['products'],rtol=1e-8)
    lo,hi = raw['L2']['ratios']['forecast_raw'][0]
    assert .5<lo<1<hi<2
    assert raw['L2']['ratios']['forecast_low'] is None


def test_outside_and_score():
    saved = json.loads((HERE/'cone.json').read_bytes())
    for group in ['L1','L2','shorter']:
        block = saved[group]
        assert block['half']['p']<.005<block['point']['p']
        assert block['wide']['spread']<.001
        assert block['half']['n']>block['point']['n']>block['double']['n']
    mask = cone.outside(np.arange(8),24,.3,2,*cone.PANELS['point'])
    assert not mask[:,0].any()
    assert mask[2,1] and not mask[3,1]
    key = 'L1-7092'
    ref = saved['trials'][key]
    r = cone.trial(key,ref['speed'])
    assert r['truth']==ref['truth']
    for name,s in r['tests'].items():
        assert s['n']==ref['tests'][name]['n']
        np.testing.assert_allclose(s['log_weights'],ref['tests'][name]['log_weights'],atol=1.e-8)
    means = np.ones((8,24,8,4))
    row = cone.test_word(np.zeros_like(means[0]),means,mask)
    assert row['spread']==0
    assert cone.ft.randomization(np.array([row['log_weights']]),[1])['p']==1
