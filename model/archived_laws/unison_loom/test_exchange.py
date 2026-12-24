"""Independent checks of timing constraints from the delivered contacts."""
from collections import defaultdict
from fractions import Fraction as F
import json
import numpy as np
import pytest
from scipy.optimize import minimize_scalar

from . import (exchange as ex, exchange_calibration as cal, exchange_count as count,
               exchange_meter as em, exchange_range as rng, travel)
from . import test_rim_paths as independent
from .travel import KEYS,HERE


def doc(s=''):
    return json.loads((HERE/f'exchange{s}.json').read_bytes())


@pytest.mark.parametrize('key',KEYS)
def test_closure(key):
    d = travel.prep(key)[-1]
    result = doc()[key]
    assert doc('_calibration')[key]['error']<em.EPS/10
    expected = ex.summary(key,d)
    assert result['graphs']==expected['graphs']
    assert result['rows']=={str(i):row for i,row in expected['rows'].items()}
    rows = d[result['clock']['rows']]
    assert np.all(rows['stay'] & (rows['age']==1))
    assert abs(np.linalg.det([rows['cross'].real,rows['cross'].imag]))>.18
    mask = ex.guaranteed(d)
    for k in (0,1):
        take = np.flatnonzero(mask[:,k])
        a = d['age'][take]
        for theta in np.linspace(ex.LOW,ex.HIGH,11):
            root = np.mod(2*(a*theta-np.angle(d['cross'][take])),2*np.pi)
            assert np.all(root>theta*(a if not k else 1))
    # Direct transitive closure. Diagonal includes the empty path.
    R = np.eye(320,dtype=bool)
    i,j = d['origin'][mask[:,0]],d['end'][mask[:,0]]
    R[i,j] = True
    for h in range(320):
        R |= R[:,h,None]&R[h]
    r = result['graphs']['full']
    assert r['at0']==sum(R[0]&R[:,0])>=281
    for direction,start,end in [('there',0,208),('back',208,0)]:
        h = start
        for e in r[direction]:
            assert mask[e,0] and d['origin'][e]==h
            h = int(d['end'][e])
        assert h==end
    # Check the earlier ambiguity on an actually rejected setting.
    theta = travel.RATE
    age = d['age']
    decrease = np.mod(2*(age*theta-np.angle(d['cross'])),2*np.pi)
    short = age*theta-decrease
    pick = (short>0)&(d['origin']!=d['end'])
    assert pick.any() and not mask[pick,0].any()
    np.testing.assert_allclose(travel.cf.plus(d[pick],short[pick]),
                               travel.cf.plus(d[pick],age[pick]*theta),atol=2.e-14)


def test_first_write_balls():
    assert cal.enclose(KEYS[0],limit=1)['error']<1.e-11


def test_sign_bounds_and_counts():
    d,part = em.paired()
    assert len(d)==1551 and part['one'].sum()==548
    assert np.all(d['origin']==d['end'][:,::-1])
    assert np.all(d['write'][:,0]==d['write'][:,1])
    visits = count.addresses(d,part)
    assert len(visits)==972 and sum(len(u)>1 for u in visits)==381
    theta = travel.RATE
    scores = em.tangent(d,theta)
    take = scores[:,0]>0
    sub = d[take]
    a = sub['age']
    slopes = theta*(sub['cross']*np.exp(-1j*theta*a)).imag
    for u in np.linspace(0.,2.,43):
        diff = travel.cf.plus(sub,theta*(a-1+u))-travel.cf.plus(sub,theta*a)
        assert np.all(diff/slopes <= u-1+1.e-12)
    # Direct expectation using both signs. Give each arm the best of a grid
    # of legal waiting times at each asymmetric split.
    for r in [.5,.8,.95,1.]:
        level,z,on,off = em.instruments(d,theta,r)
        maximum = em.maximum(level,z,on,off,theta,r)
        for x in np.linspace(r,2-r,31):
            lengths = np.sqrt(np.maximum(0,np.array([x,2-x])**2-r*r))
            u = np.linspace(0.,1.,13)[:,None,None]*lengths
            p = travel.cf.plus(d,theta*(d['age']-1+u))
            e = (p*on+(1-p)*off).max(0).prod(1)
            assert np.all(e<=maximum+1.e-11)
        raw = em.betting(d,theta,r)
        ref = doc('_meter')['L1']['all']['tests'][str(r)]
        np.testing.assert_allclose(raw[:,1].sum(),ref['log'],atol=1.e-8)
        masked = d.copy()
        masked['plus'] = ~masked['plus']
        flip = em.betting(masked,theta,r)
        np.testing.assert_allclose(flip[:,1],raw[:,3],atol=1.e-13)
        assert raw[:,3].sum()<0
        if r==.8:
            m = em.maximum(level,z,on,off,theta,0.)
            cost = np.maximum(0.,np.log(m/maximum))*raw[:,0]
            groups = sorted([sum(cost[i] for i in u) for u in visits],reverse=True)
            gap = raw[:,1].sum()+np.log(em.ALPHA)
            assert sum(groups[:12])<gap-1.e-5 and sum(groups[:13])>gap+1.e-5
            assert doc('_count')['tests']['L1']['0.8']['addresses']==13


@pytest.mark.parametrize('key',KEYS)
def test_two_directions(key):
    data = doc('_range')[key]
    info,tape,*_ = rng.ch.packet(key)
    book = rng.ch.Visits(key)
    events = defaultdict(list)
    for mode,n in [('single',1),('both',2)]:
        seen = set()
        rows = data[mode]
        assert rows[0]['bits']<1.
        for sample in rows:
            start,init,p,q = [sample[t] for t in ('early','first','send','returning')]
            a,b,w = start['D'],start['C'],start['w']
            assert (a,b) not in seen
            seen.add((a,b))
            events['isolated'].append(start)
            assert init['t']>=w
            for x,i,j in [(init,a,b),(p,a,b),(q,b,a)]:
                r = x['receipt']
                assert (x['a'],x['b'])==(r['C'],r['D'])==(i,j)
                assert x['t']==r['w']-1 and x['u']-x['t'] in (1,2)
                events['same' if x['u']==r['w'] else 'next'].append(r)
            s,t = min(p['t'],q['t']),max(p['u'],q['u'])
            l,h,m = s-w,s-init['u'],t-s
            assert h>0 and 1<=m<=n
            assert (l,h,m)==(sample['ld'],sample['lc'],sample['width'])
            # Exact maximum with nonincreasing optical periods.
            d = (F(m,l+m)+F(m,h+m))/(2+F(m,h+m))
            assert abs(float(d)-sample['ordered'])<1.e-14
            # Independent optimization over each exponential clock.
            def optimum(span):
                return -minimize_scalar(lambda u:u**(span+m)-u**span,bounds=(0.,1.),
                    method='bounded',options={'xatol':1.e-13}).fun
            # Polynomial tails can vanish at the initial search points for
            # long intervals. The tested histories stay in range.
            g = (optimum(l)+optimum(h))/(2+optimum(h))
            np.testing.assert_allclose(g,sample['geometric'],rtol=1.e-9)
            np.testing.assert_allclose(rng.limit(l,h,m,factor=sample['required_factor']),
                                       1/np.sqrt(rng.BITS),atol=1.e-12)
    independent.verify_changes(info,tape,book,events)
    # On one-write witnesses try both switches together as well.
    gates = independent.groups(info)
    for row in data['single']:
        p,q = row['send']['receipt'],row['returning']['receipt']
        i,j = p['seam'],q['seam']
        assert i!=j and p['receiver_seam']==q['receiver_seam']
        t = p['w']-1
        votes = np.tile((tape['lo'][t]>tape['hi'][t]).astype(np.int8),(4,1))
        votes[1::2,i] ^= 1
        votes[2:,j] ^= 1
        x = np.tile(np.array(book.ends[t-1],np.int8),(4,1))
        before,_ = independent.replay(gates,x,votes)
        assert len(np.unique(before[:,p['receiver_seam']],axis=0))==4
