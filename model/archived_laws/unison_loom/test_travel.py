"""Recover the measured itineraries backwards and integrate the proper times independently."""
import json
from itertools import product
from math import log,pi

import numpy as np
import pytest

from . import travel as tr, travel_chart as chart, travel_profile as profile, travel_repeat as repeat
from .load_signal import Visits
from .travel import HERE,KEYS


def doc(name):
    return json.loads((HERE/('travel'+name+'.json')).read_bytes())


def inverse(book, end, t, start):
    # At each contact use the two observed loads and the change.
    # Follow the partner's incoming strand when they exchanged.
    h = end
    back = []
    n = book.n
    switches = 0
    for k in range(t-1,start-1,-1):
        back.append(k*4*n+3*n+h)
        for loc in reversed(range(book.M)):
            i,j = book.pair[loc]
            if h not in (i,j):
                continue
            a,b,c,_,_ = book.raw[k*book.M+loc]
            if a!=c and a+b in (1,3):
                h = i+j-h
                switches += 1
            back.append(k*4*n+book.slot[loc][h]*n+h)
        if k>start:
            assert not book.signs[k-1,h]
    assert start==0 or book.signs[start-1,h]
    return h,switches,back[::-1]


def integrate(a,b,x,q,first):
    # Independent timelike geodesic solver from conservation of covariant
    # spatial momentum. Inverse scale w is affine in conformal time.
    g = -np.log(q)
    w = g*first/(1-q) if q!=1 else first
    L,R = w-g*a,w-g*b
    dt = b-a
    lo,hi = np.zeros_like(x),np.full_like(x,1.e5)
    for _ in range(55):
        p = (lo+hi)/2
        dist = dt*p*(L+R)/(np.hypot(1,p*L)+np.hypot(1,p*R))
        lo,hi = np.where(dist>x,lo,p),np.where(dist>x,p,hi)
    assert np.max(abs(dist-x))<1.e-8
    t,weights = np.polynomial.legendre.leggauss(5)
    u = (L[:,None]*(1-t)+R[:,None]*(1+t))/2
    return (dt/2)*((1/(u*np.hypot(1,p[:,None]*u)))@weights)


@pytest.mark.parametrize('key',KEYS)
def test_trips(key):
    d,arrows,legs,signs,swaps,data = tr.prep(key)
    recorded = doc('')['histories'][key]
    v = Visits(key,True)
    assert np.array_equal(np.column_stack([signs,swaps]),np.array(recorded['rows'])[:,:6])
    for s,c,leg in zip(signs,swaps,legs,strict=True):
        h,j,t,begin,sign = map(int,s)
        i,m,back = inverse(v,j,t,begin)
        assert back==leg and m==c and i==h and sign==v.signs[t-1,j]
    sites = tr.locations(key)/1.e6
    # Use the first and last active periods and intermediate times.
    i,j,k = arrows.T
    x = np.linalg.norm(sites[i,:3]-sites[j,:3],axis=1)
    for column,(q,b) in enumerate(tr.CHARTS.values()):
        ages = tr.durations(sites,arrows,v.T,q,b)
        assert np.allclose(tr.sum_legs(ages,legs),np.array(recorded['rows'])[:,6+column],
                           rtol=1.e-10,atol=1.e-10)
        for l in [0,10,22,v.T-1]:
            f = b*q**l
            u = integrate(sites[i,3],sites[j,3]+f*k,x,q,f)
            assert np.max(abs(ages[l]-u))<1.e-8
    cert = doc('_repeat')[key]
    seen = {0}
    for a,b,i,j,z in cert['tree']['tree']:
        assert (a in seen)!=(b in seen)
        seen.update([a,b])
        pair = data[[i,j]]
        assert all(pair['write']==b) and all(pair['age']==b-a)
        C = pair['cross']
        assert abs(np.linalg.det([C.real,C.imag]))>repeat.MIN
    assert seen==set(range(data['write'].max()+1))
    for entry in cert['repeat']['trips']:
        ids = [r[0] for r in entry['rows']]
        assert all(data['age'][ids]==1)
        assert len({tuple(a%1280 for a in legs[z]) for z in ids})==1
        for theta in [.5,pi/6,tr.RATE,.55]:
            c = data['cross'][ids]
            alt = (2*np.angle(c)-theta)%(2*pi)
            assert np.allclose(c.real*np.cos(theta)+c.imag*np.sin(theta),
                               (c*np.exp(-1j*alt)).real)
            for pick in product(*[[theta,z] for z in alt]):
                assert np.min(np.diff(pick))<=0<=np.max(np.diff(pick))


@pytest.mark.parametrize('key',KEYS)
def test_same_speed(key):
    z = doc('_chart')[key]
    p = np.array(z['sites'],dtype=np.int64)
    d = tr.read(key)
    assert len(z['path']) in (5,6)
    assert chart.certify(d,p)['path'][0] in range(320)
    owner = np.eye(320,dtype=bool)
    # Check every pair on the speed certificate in a second legal order.
    book = Visits(key,True)
    for i,j in book.pair:
        owner[i]=owner[j]=owner[i]|owner[j]
    for i,j in zip(z['path'],z['path'][1:]):
        assert owner[i,j] or owner[j,i]
    a,b = z['path'][0],z['path'][-1]
    assert chart.pairing()[a]==b and np.linalg.norm(p[a,:3]-p[b,:3])>2000000
    ordered = np.full((320,5),-1)
    ordered[:,0]=ordered[:,-1]=np.arange(320)
    for idx,e in enumerate(book.edge):
        for i in book.pair[idx]:
            ordered[i,book.slot[idx][i]+1]=e+320
    legs = np.diff(p[ordered],axis=1)
    legs[:,-1,3] += 1000000
    dx = legs[:,:,:3]
    dt = legs[:,:,3]
    assert np.all(dt>0) and np.all(25*(dx**2).sum(2)<16*dt**2)
    # Build actual two-segment turns with a normal along a least-aligned axis.
    unit = dx/np.maximum(1.,np.linalg.norm(dx,axis=2)[:,:,None])
    normal = np.cross(unit,np.eye(3)[np.argmin(abs(unit),axis=2)])
    normal[np.linalg.norm(normal,axis=2)==0] = [1,0,0]
    normal /= np.linalg.norm(normal,axis=2)[:,:,None]
    for period,speed in [(1.,.8),(.845,.96),(1.,.96)]:
        L = dt*period*speed
        y = normal*np.sqrt(L**2-(dx**2).sum(2))[:,:,None]/2
        for u in [dx/2+y,dx/2-y]:
            assert np.allclose(np.linalg.norm(u,axis=2),L/2)
    p[320,0]+=9000000
    with pytest.raises(ValueError):
        chart.certify(d,p)


def test_profile():
    d = profile.data()
    saved = doc('_profile')
    assert len(d)==7425
    for name,q in [('steady',1.),('slow',.9999),('growth',.999)]:
        a = saved[name]
        F = np.array([sum((1-.64*q**(-2*j))**.5 for j in range(t-k,t))
                      for t,k in zip(d['write'].tolist(),d['age'].tolist())])
        assert np.allclose(F,profile.integrals(d,.8,-log(q))[0],atol=1.e-10)
        p = tr.cf.plus(d,F*a['omega'])
        use = d['write']>24
        ll = np.log(np.where(d['plus'],p,1-p))[use].sum()
        assert abs(a['panels']['after']['early_rate']-tr.cf.score(d[use],tr.RATE)+ll)<1.e-7
    previous = -log(.999)
    for row in saved['profile']['removed']:
        assert previous==row['hi']
        previous = row['lo']
        assert row['floor']>log(20)
        for g in [row['lo'],row['hi']]:
            candidate = profile.integrals(d,.8,g)[0]
            assert tr.free(d,candidate)['lower']>log(20)-1.e-5
    assert previous<.000885 and previous==saved['profile']['retain_through']
    # Direct scan of the common frequency at the reported optimum.
    for q,tag in [(.999,'growing'),(1.,'rest')]:
        u = doc('_rates')['tracks'][tag]['scores']['all']
        t = profile.integrals(d,.8,-log(q))[0]
        a = tr.cf.plus(d,t*u['free']['theta'])
        logp = np.log(np.where(d['plus'],a,1-a)+1.e-7).sum()
        assert abs(tr.cf.score(d,tr.RATE)-logp-u['free']['lower'])<1.e-4
