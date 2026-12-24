"""Independent checks of the Loom dimension and count readings."""
import json
from math import pi
import numpy as np
import pytest
from scipy.special import roots_legendre

from . import diamond_geometry as geometry, diamond_clock as clock
from . import diamond_sky as sky, diamond_lags as lags, diamonds as reader, dimension
from .latency import packet
from .remote_trips import HERE,KEYS


def load(name):
    return json.loads((HERE/(name+'.json')).read_bytes())


def static(T,d,K):
    # A second integration at the middle event. In static coordinates the lapse
    # cancels in the volume element. Integrate over half the time by reflection.
    nodes,w=roots_legendre(152)
    q=(1+nodes)/2
    w=w/2
    t=T*q[:,None]/2
    rmax={1:np.tanh,0:lambda z:z,-1:np.tan}[K](t)
    r=rmax*(1-(1-q)**4)
    mu=T*(2*pi if d==3 else 4*pi)*rmax*r**(d-2)*w[:,None]*(w*4*(1-q)**3)
    def span(s):
        if K==1:
            return np.arccosh(np.maximum(1,np.sqrt(1-r*r)*np.cosh(s)))
        if K==-1:
            return np.arccos(np.clip(np.sqrt(1+r*r)*np.cos(s),-1,1))
        return np.sqrt(s*s-r*r)
    v=mu.sum()
    a=geometry.volume(span(t),d,K)/v
    b=geometry.volume(span(T-t),d,K)/v
    p=((a+b)*mu).sum()/v
    h=6*(a*b*mu).sum()/v
    two=3*((a*a+b*b)*mu).sum()/v-2*h
    return [v,p,h,3*p-2*two-3*h]


@pytest.mark.parametrize('d',[3,4])
def test_diamonds(d):
    for T,K in [(1,0),(.6,-1),(2.8,-1),(.4,1),(3,1),(24.0364,1),(96.1456,1)]:
        first=geometry.fractions(T,d,K)
        np.testing.assert_allclose(first,static(T,d,K),atol=3.e-7,rtol=1.e-8)
        if K==0:
            assert first[1]==pytest.approx({3:8/35,4:.1}[d])
        if K==1 and d==4:
            assert clock.ceiling(first[1],0)>T
    data=load('diamond_geometry')
    for key,sets in data.items():
        for group in sets.values():
            for model in group['models'].values():
                if not model or model['d']!=d:
                    continue
                k=model['K']
                x=model['step'] if k else 1
                comp=np.array([geometry.fractions(n*x,d,k,n=124) for n in (8,16,32)])
                comp[:,0]*=group['observed'][0][0]/comp[0,0]
                np.testing.assert_allclose(comp,model['forecasts'],atol=3.e-7,rtol=1.e-8)
                if k and x<2.5:
                    assert comp[1,0]==pytest.approx(group['observed'][1][0],abs=.00001)


def arrivals(info):
    # Propagate a distinct source bit from each home by its own received parents.
    n=len(info['neighbors'])
    reached=np.eye(n,dtype=bool)
    result=np.zeros((n,n),int)
    for _ in range(40):
        result+=~reached
        reached=reached|reached[np.array(info['neighbors'])].any(1)
        if reached.all():
            return result.T
    raise AssertionError('did not receive all sources')


def brute(d,i,a,k,y=None):
    # Form the actual relation, without the interval-size convolution.
    start=np.arange(1,k)[:,None]
    inside=(d[i]<=start)&(d[:,i]<=k-start)
    if y is not None:
        inside &= y[a:a+k-1]!=0
    t,j=np.nonzero(inside)
    before=np.zeros(len(t),np.int64)
    after=np.zeros_like(before)
    for s in range(0,len(t),256):
        u=slice(s,s+256)
        ar=t[None,:]-t[u,None]>=d[j[u,None],j[None,:]]
        before+=ar.sum(0)
        after[u]=ar.sum(1)
    n=len(t)
    one=before.sum()*(n-2)-before@(before-1)-after@(after-1)+before@after
    return [n,int(before.sum()),int(before@after),int(one)]


@pytest.mark.parametrize('key',KEYS)
def test_order(key):
    measured=load('diamonds')[key]
    info,_,y,*_=packet(key)
    signs,ds=reader.order(key)
    np.testing.assert_array_equal(y,signs)
    d=arrivals(info)
    np.testing.assert_array_equal(np.maximum(d,1),ds['parents'])
    for tag,rows in measured.items():
        if tag=='T':
            assert rows==len(y)
            continue
        sub=tag.startswith('signs_')
        for k,row in rows.items():
            n=int(k)
            if (key==KEYS[0] or sub) and (tag!='consent' or n==8):
                j=319 if sub else 0
                start=int(tag.split('_')[1]) if sub else 1
                dist=ds['parents' if sub else tag]
                assert row['counts'][j]==brute(dist,j,start,n,y if sub else None)
            if tag=='consent':
                assert row['summary']['one']['high']==0
    for tag,doc in load('dimension')[key].items():
        events=np.array(doc['events'])
        w,h,s=events.T
        assert len(set(zip(w,h)))==32
        assert np.array_equal(signs[w-1,h],s)
        if tag!='slack':
            assert np.all(s!=0)
        lag=w[None,:]-w[:,None]
        order=ds['parents' if tag=='slack' else tag][h[:,None],h[None,:]]
        masks=np.arange(1,15)
        expected=np.zeros((32,32),bool)
        expected[:14,18:]=True
        expected[:14,14:18]=(masks[:,None]>>np.arange(4))%2
        expected[14:18,18:]=expected[:14,14:18].T
        assert np.array_equal(expected,lag>=order)
        assert np.array_equal(expected,dimension.chart())
        if tag=='slack':
            assert np.all(lag[expected]-order[expected]>=1)
            missing=~expected&~np.eye(32,dtype=bool)
            assert np.all(order[missing]-lag[missing]>=2)
        if tag=='parents':
            assert [''.join(str(int(v)) for v in row) for row in expected]==doc['effects']
            assert dimension.run(key)['parents']['effects']==doc['effects']
    # Compare origins launched at 1 and 14. Imports are identical at every
    # label on all four settlements and within the active horizon through 40.
    assert info['passes']>=40
    assert np.array_equal(ds['parents'][sky.ANCHORS][:,sky.ANCHORS],np.eye(4,dtype=int)*(-13)+14)


def test_later_reports():
    data=load('diamond_sky')
    reread=sky.run()
    assert json.loads(json.dumps(reread))==data
    assert data['reassigned_errors']>400
    masks=np.asarray(data['early_masks'])
    assert np.array_equal(np.unique(masks),np.arange(1,15))
    d=arrivals(packet(KEYS[0])[0])
    sites=sky.positions(d[:,sky.ANCHORS].T<=13)[1]/sky.UNIT
    v=np.linalg.norm(sites[sky.ANCHORS,None]-sites[None,:],axis=2)
    for left,right in [(2.,2.),(2.2,1.8),(1.8,2.2)]:
        assert np.array_equal(v<left,d[sky.ANCHORS]<=13)
        assert np.array_equal(v<right,d[sky.ANCHORS]<=13)
        assert np.linalg.norm(sites[:,None]-sites[None,:],axis=2).max()<left+right
    check=lags.run()
    saved=load('diamond_lags')
    assert check['checks']==saved['checks']
    for name,v in check['repeat'].items():
        assert v['scale']==pytest.approx(saved['repeat'][name]['scale'])
        assert v['rescaled_late']==saved['repeat'][name]['rescaled_late']
    assert check['repeat']['growing']['rescaled_late']['exact']<check['repeat']['steady']['rescaled_late']['exact']
