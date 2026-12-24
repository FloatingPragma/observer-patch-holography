"""Check the selected hand intervals by local records and independent ancestry."""
import json

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from . import gap_clock as gc


def saved():
    return json.loads((gc.HERE/'gap_clock.json').read_bytes())


@pytest.mark.parametrize('key',['L2-6093','L2-7093','L2-8093','L2-9093'])
def test_traces(key):
    doc = saved()
    book = json.loads((gc.HERE/'manifest.json').read_bytes())
    stored = doc['histories'][key]
    data,rows,kept,zero = gc.read(key,book,doc['phases']['main'])
    for k in ['active','signs','triples','kept','home_zero','unmoved']:
        assert stored[k]==data[k]
    np.testing.assert_allclose(stored['coefficients'],data['coefficients'],atol=1.e-9)
    info,_,signs,_ = gc.receive(gc.HERE/'records'/key)
    seen = {}
    for triple in stored['triples']:
        a,b,c = rows[triple]
        assert a['origin']==c['origin']!=b['origin']
        assert a['age']==b['age']==c['age']
        assert a['write']>a['age'] and c['write']<=24
        for r in (a,b,c):
            i = int(r['origin'])
            t = int(r['write'])
            s = int(t-r['age'])
            assert signs[s-1,i]!=0 and signs[t-1,i]!=0
            assert not np.any(signs[s:t-1,i])
            assert signs[t-1,r['end']]==(1 if r['plus'] else -1)
        i,j = int(a['origin']),int(b['origin'])
        if i not in seen:
            seen[i] = gc.journal_range.ancestry(info['neighbors'],24,origin=i)
        out,back = seen[i]
        assert out[j]==b['write']-a['write']==c['write']-b['write']
        assert back[j]==c['write']-a['write']
    used = np.array(stored['kept']).ravel()
    assert len(np.unique(used))==len(used)==3*len(kept)
    assert not stored['unmoved']
    assert len(zero)==len(stored['home_zero'])
    assert np.all(zero[:,0]['origin']==0)


def test_gap_identity():
    for g in [.01,.03,.05,.1,3.00455]:
        G = np.arange(1,5)
        for extra in [.1,.5,1.]:
            F = gc.limit(g,G,extra)
            later,missed = gc.predict(g,G,F)
            assert not np.any(missed)
            np.testing.assert_allclose(later,G+extra,atol=1.e-8)
        # Stable waits before, between and after two equal light legs.
        x = np.exp(-g*G)
        a,b,c = np.exp(-g*np.array([.03,.09,.04]))
        d = .05*x*a*b
        first = ((a-d)*b-d)*c
        second = ((a*x-d)*b-d)*c
        flight = -np.log(first/(a*b*c))/g
        y,missed = gc.predict(g,G,flight)
        assert not np.any(missed)
        np.testing.assert_allclose(y,-np.log(second/first)/g,atol=1.e-9)
        assert np.all(y>G)
        # Variable final waits recover identical gaps and preserve both labels.
        q = np.exp(-2*g)
        leg = .25*x*(1-q)
        w1,w2 = q/(1-2*leg),q*x/(x-2*leg)
        assert np.all((w1<w2)&(w2<1))
        np.testing.assert_allclose((x-2*leg)*w2/((1-2*leg)*w1),x)


def test_frequency():
    doc = saved()
    assert doc['n']==371
    assert doc['unique']['0.0']['n']==1585
    # Rebuild the signed phasor score from the saved coefficients alone.
    records = []
    for page in doc['histories'].values():
        for t in page['kept']:
            for ix in [t[0],t[2]]:
                _,write,G,_,plus,_ = page['signs'][ix]
                lag = write-page['signs'][t[0]][1]
                records.append([*page['coefficients'][ix],G,lag,plus])
    a,b,c,G,L,hit = np.array(records).T
    def likelihood(theta,dt):
        p = a+b*np.cos(theta*dt)+c*np.sin(theta*dt)
        return np.log(np.where(hit,p,1-p)).sum()
    ref = likelihood(doc['phases']['main'],G)
    assert abs(ref-doc['profiles']['equal']['reference'])<1.e-8
    for rate in ['0.01','0.03','0.05','0.1']:
        g = float(rate)
        for scale,v in doc['profiles'][rate].items():
            z = np.exp(-g*float(scale)*L)
            dt = -np.log((np.exp(-g*G)-(1-z))/z)/g
            raw = doc['grid']['main'][rate][scale]['returned']
            assert abs(ref-likelihood(doc['phases']['main'],dt)-raw['gain'])<1.e-8
            for k in ['first','second']:
                w = v[k]
                phase = w['phase']
                assert abs(ref-likelihood(phase,dt)-w['sampled'])<1.e-8
                h = np.pi/v['cells']
                opt = minimize_scalar(lambda x:ref-likelihood(x,dt),method='bounded',
                                      bounds=(phase-h,phase+h))
                assert w['lower']<=opt.fun<=w['sampled']+1.e-7
                assert w['sampled']-w['lower']<.01
    for rate in ['0.01','0.03','0.05','0.1']:
        assert abs(doc['grid']['main'][rate]['0.0']['gain'])<1.e-9
    assert doc['profiles']['0.1']['1.0']['first']['lower']>12
    assert doc['profiles']['0.05']['1.0']['first']['sampled']<1
    assert doc['profiles']['0.01']['1.0']['first']['sampled']<0


def test_relay_and_direct():
    doc = saved()
    for g in [.01,.03,.1]:
        d = np.array([[3,6,9],[2,6,10]])
        rows = np.zeros(d.shape,dtype=[('write',int),('age',int)])
        rows['write'] = d
        y = gc.durations(rows,g,1)
        assert np.all(y[:,1]<y[:,2]/2)
        np.testing.assert_allclose(np.expm1(-g*y[:,1])*2,np.expm1(-g*y[:,2]))
    fast = max(doc['grid']['main'],key=float)
    assert doc['grid']['main'][fast]['0.25']['missed']==[371,371]
