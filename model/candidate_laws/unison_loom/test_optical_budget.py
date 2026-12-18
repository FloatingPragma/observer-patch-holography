"""Audit the optical interval bound independently of later gauge transport."""
import json
from math import erfc, log, sqrt

import numpy as np
import pytest
from scipy.stats import chi2

from . import optical_budget as b
from . import balance, local_rate as lr
from ..chime import sphere


def test_pooled_delivery_and_error_allocation():
    doc = b.run()
    assert [row['counts']['all'] for row in doc['runs'].values()]==[169,152,153,149]
    assert [row['counts']['retained'] for row in doc['runs'].values()]==[51,52,51,53]
    upper = [r['electric']['2']['duration'] for r in doc['runs'].values()]
    np.testing.assert_allclose(upper,[.172708,.297147,.604044,.438639],rtol=0,atol=1.e-6)
    expected = [[28.50835,22.27646,12.84387,4.31567,23.32258,16.63745,8.52468,2.26382,.68439],
                [9.43813,7.39679,4.25208,.96061,7.94242,6.17577,3.54082,.95140,.07960]]
    tags = ['1','2','4','8','one_percent','offset_1','offset_2','offset_4','offset_8']
    for group,row in zip(('all','retained'),expected,strict=True):
        np.testing.assert_allclose([doc['pooled'][group][t] for t in tags],row,rtol=0,atol=1.e-5)
    assert 20/450+64*erfc(b.SIGMA/sqrt(2))/2+4*.0005 < .05
    assert 16.32 < doc['pooled']['all']['paired'] < 16.33
    assert 6.04 < doc['pooled']['retained']['paired'] < log(450)
    # Rebuild the noise projection as the orthogonal complement of
    # home gradients. Use the other meter convention and all four runs.
    for key,item in doc['runs'].items():
        info,_,_,_,opening,closing,_,B = b.op.packet(key)
        D = balance.design(info)[0].astype(np.int64)
        assert not (D@np.sign(B)).any()
        q = np.linalg.qr(D[1:].T)[0]
        noise = item['noise']
        r = closing[:-1]-opening[1:]
        assert noise['df']==len(r)*(r.shape[1]-q.shape[1])
        energy = (np.sum(r**2)-np.sum((r@q)**2))/6
        assert abs(energy-noise['square'])<1.e-8
        level = chi2.cdf(energy/noise['sd_ratio']**2,noise['df'])
        assert .000499 < level < .0005
        assert noise['duration'] > item['electric']['2']['duration']
    assert doc['pooled']['retained']['offset_1'] > log(450)


def test_differences_instead_of_filtering_cumulative_readings():
    key = b.KEYS[-1]
    info,tape,y,_,_,_,_,B = b.op.packet(key)
    force = b.op.first_force(key)
    mesh,U,_,_ = lr.experiment(key,1)
    loop,_ = lr.cn.Mesh(info).evaluate(U)
    z = lr.cn.channels(loop)
    actual = (2*z[:,1]-3*z[:,3])/5
    np.testing.assert_allclose(force,actual,atol=3.e-15,rtol=0.)
    # Read the opposite home's signed transfers.
    code = sphere._codes(info).reshape(mesh.n,len(y),3).astype(int)
    raw = code[mesh.pair[:,1],:,mesh.slot[:,1]].T
    j = (raw//27-raw//3%3)[:-1]
    v,w = b.weights(B,force,j.cumsum(0)-tape['close'][:-1],2)
    D = balance.design(info)[0].astype(np.int64)
    assert not (D@v).any() and not (w@D.T).any()
    # Add a deliberately large home gradient to both meters. The filter
    # and residual noise comparison must ignore it.
    shift = (np.arange(len(j)*mesh.n).reshape(len(j),mesh.n)%17-8)@D
    v2,w2 = b.weights(B,force,j.cumsum(0)-tape['close'][:-1]+shift,2)
    assert np.array_equal(v,v2) and np.array_equal(w,w2)
    opening = (tape['lo'][1:]+tape['hi'][1:])*.5
    base = b.noise_limit(B,np.vstack([opening[0],opening]),tape['close'])
    perturbed = b.noise_limit(B,np.vstack([opening[0],opening+shift]),tape['close'])
    assert abs(base['square']-perturbed['square'])<1.e-8
    later = np.sum(w*(j[1:]-np.diff(opening,axis=0)))
    variance = 6*(np.sum(w*w)-np.sum(w[:-1]*w[1:]))
    measured = b.meter(v,w,j.cumsum(0)-opening)
    np.testing.assert_allclose([v@(j[0]-opening[0]),later,sqrt(variance)],
                               [measured['first'],measured['later'],measured['later_se']])
    assert abs(measured['ratio']-1.81621747)<1.e-7
    # Allocate the entire remaining optical interval to each corner's
    # most favourable time, independently, with adversarial trace signs.
    price = np.max(abs(w@B),axis=0)
    cost = v@B*actual
    assert (cost > price).all()
    initial = np.geomspace(.01,10.,len(force))
    initial[::3] = 0
    for g in (.05,.5,3.):
        times = np.r_[0.,g,g+np.geomspace(.001,20.,len(w))]
        weight = -np.diff(np.exp(-times))
        assert weight[1:].sum() <= weight[0]/np.expm1(g)+1.e-12
        assert price@initial*weight[1:].sum() <= cost@initial*weight[0]/np.expm1(g)
    C = np.sign(B).astype(np.int64)
    for first,later in [(-v,w),(v,10*w)]:
        with pytest.raises(ValueError,match='unfunded'):
            b.check_filter(C,(first*b.GRID).astype(np.int64),
                           (later*b.GRID).astype(np.int64),force)
    # A constant residual and a reversed guide cannot establish the bound.
    for block in (np.ones_like(opening),-j.cumsum(0)+opening):
        assert b.meter(v,w,block)['duration'] is None


def test_compare_sign_design_to_first_native_pulse_and_cycle_bounds():
    manifest = json.loads((b.op.HERE/'manifest.json').read_bytes())
    for key in b.KEYS:
        info,tape,y,*_ = b.op.packet(key)
        x = b.cf.observations(key,manifest,stop=1,independent=True)
        forecast = b.reader.replay(info,tape,y,stop=1)['prob'][0,x['end']]
        length = b.cycle_lengths(x)
        assert np.all(length>=1)
        # Permutation powers give the first return to the same address.
        i = x['origin']
        successor = np.arange(320)
        successor[i] = x['end']
        cursor = i
        for k in range(1,length.max()+1):
            cursor = successor[cursor]
            np.testing.assert_array_equal(cursor==i,k%length==0)
        cap = .039*length
        p,q = b.projection(x,cap)
        np.testing.assert_allclose(forecast,p,atol=2.e-15,rtol=0)
        # Independent real-trig scan, including the case cap > pi/6.
        for phase in np.linspace(0,cap,257):
            r = x['offset']+x['cross'].real*np.cos(phase)+x['cross'].imag*np.sin(phase)
            gain = r*p/q+(1-r)*(1-p)/(1-q)
            assert max(gain) < 1+1.e-12
        for free in (None,4.):
            a,c = b.projection(x,free)
            assert np.array_equal(a,c)
        with pytest.raises(ValueError,match='permutation'):
            b.cycle_lengths(x[[0,0]])
