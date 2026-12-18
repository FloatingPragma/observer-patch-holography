"""Independent bit sets, endpoint comparisons, phase envelopes and controls."""
import json
from math import log

import numpy as np
import pytest

from . import moving_hand as moving, order_rate as order, clock_fit as cf
from .latency import packet
from .remote_trips import Visits, HERE, KEYS


def load(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def propagated(info,book,mode):
    # Reverse a list of appointment dependencies and follow bit sets.
    parent = [1<<h for h in range(book.n)]
    if mode:
        for a,b in reversed(book.pair):
            parent[a] = parent[b] = parent[a]|parent[b]
    for i,near in enumerate(info['neighbors']):
        for x in near:
            parent[i] |= 1<<x
        if mode:
            for j,b in enumerate(info['faces']):
                if set(info['faces'][i])&set(b):
                    parent[i] |= 1<<j
    d = np.zeros((book.n,book.n),int)
    for h in range(book.n):
        old = more = 1<<h
        lag = 0
        while more:
            lag += 1
            step = 0
            while more:
                low = more & -more
                step |= parent[low.bit_length()-1]
                more -= low
            more = step & ~old
            old |= step
            left = more
            while left:
                index = (left & -left).bit_length()-1
                d[h,index] = lag
                left ^= 1<<index
        assert old==(1<<book.n)-1
    return d


@pytest.mark.parametrize('key',KEYS)
def test_actual_order(key):
    data = load('moving_hand')
    info,*_ = packet(key)
    book = Visits(key,True)
    expected = load('order_rate')['order'][key]
    for name,m in [('parents',False),('contacts',True)]:
        d = propagated(info,book,m)
        np.testing.assert_array_equal(d,order.delays(info,Visits(key),m))
        for loss in range(3):
            pairs = order.pick(d,book.T,loss)
            doc = expected[name+str(loss)]
            assert len(pairs)==doc['n']==320
            assert pairs[0]['relay']==doc['zero']['relay']
            for row in pairs:
                i,j = row['sender'],row['relay']
                a,b,c = row['early']
                assert b-a+loss<d[i,j] and c-b+loss<d[j,i]
                u,v,w = row['late']
                assert v-u==d[i,j] and w-v==d[j,i]
                h = row['limit']
                def ratio(scale):
                    y = np.exp(-h*scale*np.arange(book.T))
                    return (y[a-1]-y[c-1])/(y[u-1]-y[w-1])
                assert ratio(1)==pytest.approx(1,abs=1.e-9)
                assert ratio(.99)<1<ratio(1.01)
        if m:
            for i,a,b,end,p,r,stay,sign in data['contacts2'][key]:
                assert 1<=a<b<=52 and 1<=p<r<=book.T
                assert p-a+2<d[i,0] and b-p+2<d[0,i] and r-b==d[i,0]
                assert i!=0


def test_clock_scores():
    got = moving.run()
    saved = load('moving_hand')
    assert got['contacts2']==saved['contacts2']
    for tag,panels in got['tests'].items():
        for name,q in panels.items():
            for subset in ['all','both_signs','omit_longest','tighter','tighter_mirror']:
                assert q[subset]==pytest.approx(saved['tests'][tag][name][subset],abs=.0001)
    assert got['tests']['contacts2']['long']['all']['n']==902
    assert got['tests']['contacts2']['long']['both_signs']['log_e']>50
    assert got['tests']['contacts2']['all']['all']['log_e']<0
    assert got['tests']['contacts2']['all']['tighter']['log_e']>7
    assert got['tests']['contacts2']['all']['tighter_mirror']['log_e']<0
    for key in KEYS:
        d = cf.observations(key,load('manifest'),stop=52)
        for sym in [True,False]:
            tt = np.linspace(-moving.CAP if sym else 0,moving.CAP,641)
            vals = np.array([cf.plus(d,x) for x in tt])
            peak = np.where(d['plus'],vals.max(axis=0),1-vals.min(axis=0))
            bound = moving.optimum(d,moving.CAP,sym)
            assert np.all(peak<=bound+1.e-12)
            assert np.max(bound-peak)<2.e-7


def test_motion_and_unreflected_pairs():
    # Non-radial motion subtracts angular speed squared from the clock.
    rng = np.random.default_rng(77)
    u,v,a,b = rng.uniform(0,4,(4,2000))
    u += 1
    clock = 2*np.sqrt(a*b*rng.uniform(size=len(u)))/(u+v)
    assert np.all(clock<=a/u**2+b)
    # Positive separation far below the smallest conformal step.
    # All forward orders are respected, additional timelike pairs appear.
    m = np.exp(-3.*np.arange(165))
    delta = (m[-2]-m[-1])/2
    assert 0<delta<np.min(m[:-1]-m[1:])
    assert delta<m[0]-m[10]
    # Without a return, a comoving receiver beyond the horizon can
    # remain spacelike to the centre event for arbitrarily many cycles.
    assert (2>np.abs(1-m)).all() and log(m[0]/m[-1])>2


def test_stationary_intervals():
    d = order.run()
    old = load('order_rate')
    for tag,p in d['signals'].items():
        for name,x in p['panels'].items():
            for key in ['total','omit_longest']:
                assert x[key]==pytest.approx(old['signals'][tag]['panels'][name][key],abs=.0001)
    assert d['signals']['no_links']['panels']['contacts2']['total']['log_e']>30


def test_radial_integral():
    from scipy.integrate import quad

    # U and V linear along the path. Integrate the metric, independently
    # of the endpoint function. A radial geodesic can also approach the bound.
    rng = np.random.default_rng(302)
    for _ in range(80):
        u = 1+rng.random()*10
        a = rng.random()*(u-1)
        v = rng.random()
        b = v*rng.random()
        time = quad(lambda t: 2*np.sqrt(a*b)/(u+v-(a+b)*t),0,1)[0]

        def endpoint(t):
            return np.arccosh(1+2*(1-v+b*t)/(u+v-(a+b)*t))

        assert time<=endpoint(1)-endpoint(0)+1.e-12
        assert endpoint(1)<np.arccosh(3)
    # The equality path has V=(U-1)/(U+1) from U=infinity to U=1.
    # In x=1/U, V=(1-x)/(1+x) and the speed simplifies at x=0.
    near = quad(lambda x: 2*np.sqrt(2)/(1+2*x-x*x),0,1)[0]
    assert near==pytest.approx(np.arccosh(3))
    assert moving.TIGHT==pytest.approx(near*log(3)/(2*np.pi))
