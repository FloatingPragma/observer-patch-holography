"""Compare the angular scores to independent sums over the delivered reports."""
from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.special import ndtri, ndtr

from .profile_readings import HERE, KEYS, packet, chart
from . import field_tag, reader, reach
from .profile_tag import summarize
from .profile_front import inspect
from .profile_clock import panels, electric


def saved(label):
    return json.loads((HERE/f'profile_{label}.json').read_bytes())


@pytest.mark.parametrize('key',KEYS[4:])
def test_report_decoder(key):
    assert sha256((HERE/'manifest.json').read_bytes()).hexdigest()==(
        'e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902')
    info,tape,_,j,o,c,_,B = packet(key)
    p = panels([key])
    v = electric([key])
    xyz = chart(info['faces']).xyz
    assert np.array_equal(np.unique(np.flatnonzero((B!=0).sum(0)==5)),np.arange(12))
    mesh = reader.layout(info)
    raw = (tape['lo'][0]-tape['hi'][0])/np.sqrt(12)
    z0 = (tape['lo'][0]-tape['hi'][0])*np.sqrt(reader.S)/2
    # Independent contractions for each masked question and all angles.
    loop = np.zeros_like(p.y)
    power = np.zeros_like(p.y)
    volt = np.zeros_like(v.y)
    flux = np.cumsum(j[:43],axis=0)
    readings = .5*(c[:43]+o[1:44])-flux
    marks = np.zeros((44,162,4))
    wires = np.zeros((43,480))
    wl = np.cos(np.arange(p.y.size)).reshape(p.y.shape)
    we = np.sin(np.arange(v.y.size)).reshape(v.y.shape)
    for s in range(12):
        sites = np.flatnonzero(B[:,s])
        def settings(initial):
            u = 2*ndtr(abs(initial[sites]))-1
            bits = (u>=.5).astype(int)
            centre = np.ldexp(np.floor(np.ldexp(u%.5,40))+.5,-40)
            a = initial.copy()
            b = initial.copy()
            a[sites] = np.sign(initial[sites])*ndtri(.5*(1+centre+.5*bits))
            b[sites] = np.sign(initial[sites])*ndtri(.5*(1+centre+.5*(1-bits)))
            return a,b,2*bits[0]-1
        # The independent, unexposed order is actual minus counterfactual.
        actual,other,truth = settings(z0)
        # Reverse the two propagation algorithms used in the saved readings.
        x,y = [reach.independent(info,z,j[:44]) for z in (actual,other)]
        a,b,truth2 = settings(raw)
        assert truth==truth2
        left,right = (field_tag.predict(mesh,q,j[:43]) for q in (a,b))
        def unforced(means):
            return -np.cumsum((2*means[:,:,1]-3*means[:,:,3])@B.T,axis=0)/15
        # Match the reader's arithmetic near a switch of the unit projection.
        def drive(means):
            z = (2*means[:,:,1]-3*means[:,:,3])/5
            out = -reader.H*np.cumsum(z@B.T,axis=0)
            np.testing.assert_allclose(out,unforced(means),atol=1.e-9)
            return out
        r1,r2 = drive(left),drive(right)
        def direction(diff):
            mag = np.linalg.norm(diff,axis=-1)
            tiny = mag<=1.e-6
            diff[tiny]=0.
            diff[tiny,0]=truth
            return diff/np.linalg.norm(diff,axis=-1,keepdims=True)
        for idx,cos in enumerate(p.cos):
            corners = np.flatnonzero(abs(xyz@xyz[s]-cos)<1.e-8)
            assert len(corners)*12==p.count[idx]
            u = direction(x[:,corners]-y[:,corners])
            target = tape['rate'][:44,corners]
            loop[:,idx] += (u*(target-(x[:,corners]+y[:,corners])/2)).sum(axis=(1,2))
            power[:,idx] += (u*(x[:,corners]-y[:,corners])/2).sum(axis=(1,2))
            marks[:,corners] += u*wl[:,idx,None,None]/p.count[idx]
            for vertex in corners:
                edges = np.flatnonzero(B[:,vertex])
                direction_e = direction(r1[:,edges]-r2[:,edges])
                difference = readings[:,edges]-.5*(r1[:,edges]+r2[:,edges])
                volt[:,idx] += np.sum(direction_e*difference,axis=1)
                wires[:,edges] += direction_e*we[:,idx,None]/v.count[idx]
    np.testing.assert_allclose(loop/(p.count*np.sqrt(3)),p.y,atol=2.e-7)
    np.testing.assert_allclose(power/(p.count*np.sqrt(3)),p.mu,atol=2.e-7)
    np.testing.assert_allclose(volt/(v.count*np.sqrt(3)),v.y,atol=2.e-7)
    np.testing.assert_allclose(np.linalg.norm(marks),p.error(wl),atol=2.e-7)
    np.testing.assert_allclose(np.linalg.norm(wires)/np.sqrt(2),v.error(we),atol=2.e-7)


@pytest.mark.parametrize('key',KEYS[4:])
def test_message_scores(key):
    control = saved('tag')['histories'][key]
    front = saved('front')
    # Recompute all 32 branches by prefix and suffix products, not ring rotation.
    reports = inspect(key,front['models'],control)
    if key in front['held']:
        for k,r in reports.items():
            ref = front['held'][key][k]
            for name in ['loop','electric']:
                np.testing.assert_allclose(r['scores'][name],ref['scores'][name],atol=5.e-5)
    assert control['corners']==[57,58,59,60,61]
    assert control['truth']==reports['point']['truth']


def test_tag_ranks():
    doc = saved('tag')
    r = summarize(doc['histories'])
    assert r==doc['results']
    assert r['early_both']['upper_rank']==32**4
    assert r['late_both']['upper_rank']==1
    assert r['late_loop']['upper_rank']==17
    assert r['late_electric']['upper_rank']==53
