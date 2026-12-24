"""Checks of clock bounds, angular fits and alternatives under finite aperture."""
import json
import numpy as np
from scipy.stats import ncx2

from . import profile_clock as clock, profile_proper as proper, profile_joint as joint
from . import profile_static as other, profile_support as support
from .profile_fit import HERE, KEYS, panels
from .profile_front import masks
from .profile_tag import ranks
from .latency import packet


def saved(label):
    return json.loads((HERE/f'profile_{label}.json').read_bytes())


def test_response_bounds():
    doc = saved('clock')
    prop = saved('proper')
    for channel,p in [('loop',panels()),('electric',clock.electric())]:
        case = doc[channel]
        for k,v in case['choices'].items():
            g = float(k)
            z = clock.result(p,v)
            assert abs(z['tail10']-case['measured'][k]['tail10'])<1.e-7
            a,b,h = v['early']
            x,y,l = v['late']
            assert b<x and a+h>b and x+l>y
            # Check all pairs of measured windows, not just their endpoints.
            for rate in (g,g+1.e-5,g+.05,3.01):
                early = np.exp(-rate*np.arange(a,b+1))*(1-np.exp(-rate*h))
                late = np.exp(-rate*np.arange(x,y+1))*(1-np.exp(-rate*l))
                assert min(early)>max(late)
        assert case['measured']['0.2']['tail10']<.001
        for k,v in prop[channel]['choices'].items():
            i,j = v['bands']
            gap = v['early'][2]
            assert v['limit']<float(k)
            for rho in np.linspace(.01,1,101):
                d = np.sqrt((1-rho)**2+2*rho*(1-p.cos))
                assert np.log((d[-1]-d[i])/(d[-1]-d[j]))/gap <= v['limit']+1.e-9
        readings = proper.assess(p,prop[channel]['choices'])
        assert readings['far']['z']>10
        assert readings['results']['0.1']['tail10']<1.e-5
    assert doc['transfer']['0.1']['tail10']<.003
    assert abs(prop['electric']['noise']['far']['z'])<1
    # Signed and normalized separately, before and after subtracting the centre.
    for name in ['closing','opening']:
        assert prop['electric'][name]['results']['0.075']['z']>2.5
        assert prop['electric'][name]['far']['z']>6


def test_angles_time_and_aperture():
    p = panels()
    theta = np.arccos(p.cos)
    for wide in [False,True]:
        corrected = theta-wide*joint.EDGE
        assert min(corrected)>0
        for r in [.25,.8,1.]:
            f = joint.fractions(p,r,wide)
            np.testing.assert_allclose(f,np.hypot(np.cos(corrected)-r,np.sin(corrected))/(1+r))
            for g in [-.02,0.,.005,.05,3.]:
                t = joint.delays(f,g,33.)
                assert np.all(np.diff(t)>0)
                if g:
                    np.testing.assert_allclose(np.expm1(-g*t)/np.expm1(-g*33.),f,atol=1.e-10)
                if g>0:
                    lead = -np.expm1(-g*33.)/g*f
                    assert np.all(lead<=t)
                    age = np.arange(44)[:,None]
                    np.testing.assert_allclose(age-lead-(t-lead),age-t,atol=1.e-10)
    assert np.all(joint.fractions(p,1.,True)<joint.fractions(p,1.,False))
    # The wider source actually changes the set used for early messages.
    info,_,_,_,_,_,_,B = packet(KEYS[6])
    models = saved('front')['models']
    sets = masks(info,B,models)
    assert np.sum(sets['ring'][0])<np.sum(sets['point'][0])
    for kind,pair in sets.items():
        assert np.all((pair[0][:-1].astype(int)@(B.T!=0))[pair[1]]==2)
        assert not np.any(pair[0][:,0])
        if models[kind].get('received'):
            first,close = sets[kind.removeprefix('received_')]
            np.testing.assert_array_equal(pair[0],first)
            np.testing.assert_array_equal(pair[1],first[1:].astype(int)@(B.T!=0)==2)
            assert np.all(~pair[1]|close)
    assert sets['received_ball_steady'][1].sum()<sets['ball_steady'][1].sum()


def test_training_and_validation():
    data = saved('joint')
    train = [f(KEYS[4:6]) for f in (panels,clock.electric)]
    held = [f(KEYS[6:]) for f in (panels,clock.electric)]
    for k in ['steady','expanding','arc']:
        row = data['selected'][k]
        fit = joint.predict(train,row)
        expected = data['tests'][k]
        chi = 0.
        for p,x,stored in zip(held,fit,data['values'][k],strict=True):
            np.testing.assert_allclose(x,stored,atol=1.e-8)
            for obs,mean,cov in zip(p.y,x,p.cov,strict=True):
                chi += np.linalg.norm(np.linalg.solve(np.linalg.cholesky(cov),obs-mean))**2
        assert abs(chi-expected['q'])<1.e-6
        assert abs(ncx2.cdf(chi,expected['n'],expected['upper']**2*expected['n'])-.005)<1.e-7
    assert data['tests']['expanding']['guide_direction']>10
    assert data['tests']['calibration']['q']<data['tests']['expanding']['q']
    width = saved('width')
    alternative = saved('static')['comparisons']
    for name,group in width.items():
        row = group['ball_grow']
        fit = joint.predict(train,row)
        assert abs(joint.assessment(held,fit)['q']-row['result']['q'])<1.e-6
        # Reproduce one independent calibration with the held responses absent.
        rebuilt = joint.calibrate(train,row['kind'],row['g'],row['wide'],row['extra'])
        assert abs(rebuilt['training']-row['training'])<1.e-6
        alt = alternative[name]['ball']
        check,pred = other.fixed(train,1.,row['wide'],row['extra'],alt['front'])
        assert abs(check['training']-alt['training'])<1.e-6
        assert abs(joint.assessment(held,pred)['q']-alt['held']['q'])<1.e-6
        assert abs(sum(x['gain'] for x in alt['individual'].values())-alt['held']['gain'])<1.e-6
    assert width['point']['ball_grow']['g']>width['both']['ball_grow']['g']
    support_fit = saved('support')['ring']
    for k in ['ball_grow','ball_steady','ball_shrink']:
        row = support_fit[k]
        meta,pred = support.matched(train,row['kind'],row['g'],True)
        assert abs(meta['training']-row['training'])<1.e-6
        assert abs(joint.assessment(held,pred)['q']-row['held']['q'])<1.e-6
        for i,x in enumerate(pred,1):
            assert not np.any(x[np.arange(len(x))[:,None]<train[0].hops-i])
    assert abs(support_fit['ball_steady']['held']['gain'])<support_fit['ball_steady']['held']['se']


def test_front_scores():
    report = saved('front')
    for k,r in report['results'].items():
        panel = [x[k] for x in report['held'].values()]
        assert ranks(panel,['loop','electric'])==r['both']
    assert report['results']['ball_steady']['both']['upper_rank']==1
    assert report['results']['ring_graph']['both']['upper_rank']==1024
