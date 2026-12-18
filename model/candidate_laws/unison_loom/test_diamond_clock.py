"""Check clock alternatives by a second bound with no graph optimization."""
from math import log,pi
import numpy as np
import pytest
from . import diamond_clock as dc, diamond_pairs as pairs, return_clock, clock_fit as cf
from .test_diamonds import KEYS,load,reader


def envelope(d,phi,either):
    # A sampled lower and upper envelope with a Lipschitz remainder.
    x=np.linspace(-phi if either else 0.,phi,1025)
    values=cf.plus(d[:,None],x[None,:])
    e=abs(d['cross'])*(x[1]-x[0])/2
    low,high=dc.clip(d,phi,either)
    assert np.all(low>=values.min(1)-e-1.e-11)
    assert np.all(high<=values.max(1)+e+1.e-11)
    assert np.all(low<=values.min(1)+1.e-11)
    assert np.all(high>=values.max(1)-1.e-11)
    return low,high


def cover(values,g):
    # Each bag contains pairwise incompatible fast clocks. Removing at most
    # its common weight bounds the loss even if all bags overlap.
    rem=np.maximum(0.,values)
    penalty=0.
    while rem.max()>0:
        bag=[]
        free=rem>0
        while free.any():
            i=int(np.argmax(rem*free))
            assert (g[i,bag]).all() and not g[i,i]
            bag.append(i)
            free &= g[i]
        w=rem[bag].min()
        rem[bag]-=w
        penalty+=w
    return penalty


def test_clock():
    data=load('diamond_clock')
    theta=data['theta']
    series=[return_clock.read(key,theta)[0] for key in KEYS]
    masks=dc.intervals(series,1,32)
    assert sum(map(len,masks))==4941
    row=data['all']['tests']['parents']
    for eps in (0,.1,.25):
        limit=dc.ceiling(row['largest'],eps)*log(3)/(2*pi)
        for rev in (False,True):
            docs=row[str(eps)]['bets']['either' if rev else 'positive']
            for div,record in zip([1,2,4],docs,strict=True):
                score=dc.prediction(masks,theta,limit,rev,div)
                assert score==pytest.approx(record,abs=.0001)
            p=cf.plus(masks[0],masks[0]['age']*theta)
            lo,hi=envelope(masks[0],limit,rev)
            q=np.clip(p,lo,hi)
            for trial in [lo,hi]:
                assert (trial*(p/q)+(1-trial)*(1-p)/(1-q)).max()<1+1.e-10
    # The reported stationary-rate exclusion survives finer cells.
    d=np.concatenate(masks)
    profile,loss=dc.constant(d,theta,9200)
    assert profile['minimum']>.51 and profile['maximum']<.55
    assert loss(row['0.25']['phase']/32)>530


def test_flexible_pairs():
    receipts=load('diamond_pairs')
    theta=load('diamond_clock')['theta']
    sums={k:0. for k in ['all','either','margin']}
    for key in KEYS:
        _,ds=reader.order(key)
        data=return_clock.read(key,theta)[0]
        for start in (1,14,27):
            full=dc.intervals([data],start,13)[0]
            for tag in sums:
                saved=receipts[key][str(start)][tag]
                g=pairs.conflicts(ds['parents'],2 if tag=='margin' else 0)
                assert g.sum()==2*saved['edges']
                # Independently maximize each sign ratio over its two endpoints.
                p=cf.plus(full,full['age']*theta)
                lo,hi=envelope(full,log(3)**2/(2*pi),tag=='either')
                q=np.clip(p,lo,hi)
                lr=np.where(full['plus'],p/q,(1-p)/(1-q))
                scores=np.bincount(full['origin'],weights=np.log(lr),minlength=320)
                np.testing.assert_allclose(scores,saved['origins'],atol=1.e-5)
                chosen=saved['clique']
                assert not g[chosen][:,chosen].any()
                assert sum(scores[chosen])==pytest.approx(saved['debit'],abs=.0005)
                hi_loss=cover(scores,g)
                assert hi_loss>=saved['debit']-.0005
                if start==1:
                    sums[tag]+=scores.sum()-hi_loss
            assert receipts[key][str(start)]['contacts']['edges']==0
    assert sums['all']>90 and sums['either']>85 and sums['margin']>60
