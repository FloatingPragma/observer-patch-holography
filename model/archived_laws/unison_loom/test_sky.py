"""Test direct angular integration, sample causality, shared errors and signs."""
import json

import numpy as np
import pytest
from scipy.special import comb
from scipy.integrate import quad

from . import sky as s, sky_current as quiet
from .law import HERE


def test_delivery_prediction_never_sees_closing(monkeypatch):
    key = 'L2-7093'
    info,tape,signs,receipts = s.receive(HERE/'records'/key)
    d,c,delivery = s.packet(key)
    assert [(x['receiver'],x['lag']) for x in delivery]==[(0,23),(319,21)]
    assert [x['seal']-1 for x in delivery]==[110,108]
    tape['close'][:] = np.nan
    tape['lo'][1:] = np.nan
    tape['hi'][1:] = np.nan
    monkeypatch.setattr(s,'receive',lambda folder:(info,tape,None,receipts))
    other,missing,_ = s.packet(key)
    assert np.isnan(missing).all()
    for key in d:
        np.testing.assert_array_equal(d[key],other[key])
    for l in (1,2):
        ref = s.forecast(d,l,4,3.)[0]
        other['g'][12:]=0
        other['j'][12:]=0
        result = s.forecast(other,l,4,3.)[0]
        np.testing.assert_allclose(result[:9],ref[:9],atol=1.e-12)
        assert np.linalg.norm(ref-result)>1


def test_angular_integral_and_the_kick():
    d,c,_ = s.packet('L2-6093')
    for l,col in [(1,0),(2,3)]:
        k = d['k'][col]
        w = 2*np.arcsin(s.H*k/2)/s.H
        A = np.sqrt(w*s.H/np.sin(w*s.H))
        def direct(x,p,u):
            q = x/A
            pi = A*(p+s.H*k*k*x/2)
            co,si = np.cos(w*s.H*u),np.sin(w*s.H*u)
            return (co*pi-w*si*q)/A+s.H*k*k*A*(co*q+si*pi/w)/2
        for g in [0.,.08,3.00455]:
            n,t = 2,5
            rho = np.tanh(n*g/2)
            R,shift = s.probe(len(c),n,g,l,k)
            value = (R@c[:,col]+shift*d['x0'][col])[t]
            total = 0.
            for j in range(n):
                x = d['x0'][col]+s.H*sum(c[:t+j,col])
                p = c[t+j,col]
                assert direct(x,p,1.)==pytest.approx(p)
                def cosine(u):
                    return ((1+rho)*np.exp(-g*u)-1)/rho if g else 1-2*u/n
                def integrand(z):
                    u = np.log((1+rho)/(1+rho*z))/g if g else n*(1-z)/2
                    poly = z if l==1 else (3*z*z-1)/2
                    return poly*direct(x,p,u-j)/(2*(1+rho*z))
                total += quad(integrand,cosine(j+1),cosine(j),epsabs=1e-12)[0]
            assert value==pytest.approx(total,abs=1.e-10)
            assert not np.any(R[t,t+n:])


def test_sky_scores_and_ambiguity():
    ref = json.loads((HERE/'sky.json').read_text())
    report = s.run()
    for name in ['L1','L2','shorter']:
        for tag,rows in report['scores'][name].items():
            for code,row in rows.items():
                assert row==pytest.approx(ref['scores'][name][tag][code],abs=1e-6)
        base = json.loads((HERE/'surface.json').read_text())[name]['joint']['native']
        first = report['scores'][name]['modular_1']['balance']
        assert first['dof']==base['n']
        assert first['chi2']==pytest.approx(base['chi2'])
    for name in ['flat','slow','modular']:
        assert report['scores']['L2'][name+'_4']['balance']['upper']>.3


def test_persistence_and_independent_control():
    r = quiet.run()
    for group in ['all','L1','L2']:
        for row in r[group].values():
            n,a = row['n'],row['all_equal']
            if n<=100:
                p = sum(comb(n,k)*.125**k*.875**(n-k) for k in range(a,n+1))
                assert row['upper']==pytest.approx(p)
    assert r['all']['pairs']['all_equal']==521
    assert r['all']['edges']['upper']<4.e-9
    assert min(r['all'][k]['upper'] for k in ['noise','modes'])>.1
