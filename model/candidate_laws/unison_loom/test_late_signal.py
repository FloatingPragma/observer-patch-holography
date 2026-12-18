"""Audit the later choices under both service orders and an independent loop calculation."""
import json
from itertools import product
import numpy as np
import pytest

from ..chime import sphere
from ..unison.candidate import appointments
from . import bearing_budget as bb, later, reach, reader, first_reply
from .law import HERE, BOOKINGS
from .latency import packet


def visit(layers,index,loads,bits):
    # Vectorize the two-site arithmetic over all branches of the audit.
    out = np.zeros_like(bits,dtype=int)
    for step,a,b,_,_ in layers:
        e = index[step]
        total = loads[:,a]+loads[:,b]
        half = total//2
        take = np.where(bits[:,e],total-half,half)
        out[:,e] = take-loads[:,a]
        loads[:,a],loads[:,b] = take,total-take
    return out


@pytest.mark.parametrize('key',[f'L{l}-{s}' for l,s in BOOKINGS])
def test_reversible_allocation(key):
    info,tape,_,j,*_ = packet(key)
    mesh = reader.layout(info)
    visits,pairs,index,_,_ = appointments(info)
    assert visits==info['partners']
    _,events = later.verified(info,tape)
    bits = tape['lo']>tape['hi']
    codes = sphere._codes(info).reshape(mesh.n,-1,3).transpose(1,0,2).astype(int)
    # Exhaust every assignment within a block. The end loads then agree, so
    # this verifies the full product of blocks without an exponential run.
    start,variants,target,stop,ends = [],[],[],[],[]
    for t in sorted({p[0] for p in events}):
        block = [(e,x) for u,e,x in events if t==u]
        for labels in product((0,1),repeat=len(block)):
            change = j[t:t+2].copy()
            coins = bits[t:t+2].copy()
            for (e,old),new in zip(block,labels,strict=True):
                assert old==int(coins[0,e])
                coins[0,e] = new
                change[0,e] += new-old
                change[1,e] -= new-old
            start.append(codes[t,:,0]//27)
            variants.append(coins)
            target.append(change)
            stop.append(info['stop_flags'][t+1:t+3])
            ends.append(codes[t+1,:,-1]//3%3)
    v = np.array(variants)
    for rev in (False,True):
        layers = sphere._layers(pairs,visits,rev)
        loads = np.array(start)
        for k in (0,1):
            flux = visit(layers,index,loads,v[:,k])
            np.testing.assert_array_equal(flux,np.array(target)[:,k])
            flags = np.any(loads==0,axis=1).astype(int)+2*np.any(loads==2,axis=1)
            np.testing.assert_array_equal(flags,np.array(stop)[:,k])
        np.testing.assert_array_equal(loads,ends)
        # The independent sign flips at preparation also keep every gain.
        contrast = np.sqrt(reader.S)*(tape['lo'][0]-tape['hi'][0])/2
        listeners,remote,even = first_reply.settings(info,mesh,contrast)
        choices,truth = first_reply.panels(contrast,remote&even,'sign')
        loads = np.tile(info['initial_loads'],(32,1))
        gains = visit(layers,index,loads,choices>0)
        np.testing.assert_array_equal(gains,np.tile(j[0],(32,1)))


def test_separate_clock_and_bearing():
    # Uniform angular support of both incident triangles, including their interiors.
    key = 'L2-9093'
    info,tape,_,j,_,_,_,B = packet(key)
    rows = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
    item,bounds,remote = bb.test_map(info,B,rows)
    assert item['corners']==126
    assert np.min(bounds)>.24
    for label,mask in bb.bulk_masks(bounds,remote,rows):
        for i,(t,_,_) in enumerate(rows):
            budget = np.exp(-bb.GAMMA*t)-np.exp(-bb.GAMMA*np.arange(44))
            assert not np.any(mask & (budget[:,None]>=float(label)*bounds[i]))
    # The separating normal (1,1,2)/sqrt(6) maximizes its smallest
    # component subject to orthogonality to (1,1,-1). Normalizing
    # directions inside the triangle can only improve this lower bound.
    sample = np.eye(3)
    y = np.array([1.,1.,-1.])/np.sqrt(3)
    assert bb.separation(sample,y)==pytest.approx(1/np.sqrt(6))
    rotation = np.array([[.6,-.8,0],[.8,.6,0],[0,0,1.]])
    assert bb.separation(sample@rotation,y@rotation)==pytest.approx(1/np.sqrt(6))
    assert bb.separation(sample,-np.ones(3)/np.sqrt(3))==1.
    assert bb.separation(sample,np.ones(3)/np.sqrt(3))==pytest.approx(0.,abs=1.e-12)


def test_ledger_folding():
    info,tape,_,j,*_ = packet('L2-8093')
    rows = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
    base,truth,labels = later.changes(j,rows)
    for k,y in enumerate(labels):
        other = later.alternative(base,rows,y)
        relabel = [(t,e,int(b)) for (t,e,z),b in zip(rows,y,strict=True)]
        alt,key,orbit = later.changes(other,relabel)
        assert key==k
        np.testing.assert_array_equal(alt,base)
        np.testing.assert_array_equal(orbit,labels)
        np.testing.assert_array_equal(j.sum(axis=0),other.sum(axis=0))


def test_late_information():
    table = json.loads((HERE/'reach.json').read_bytes())
    maps = json.loads((HERE/'bearing_budget.json').read_bytes())
    x = []
    for key,row in table['results'].items():
        info,tape,_,j,_,_,_,B = packet(key)
        rows = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
        item,bear,remote = bb.test_map(info,B,rows)
        assert item['corners']==maps['maps'][key]['corners']
        base,word,labels = later.changes(j[:44],rows)
        assert word==row['truth']
        z = (tape['lo'][0]-tape['hi'][0])*np.sqrt(reader.S)/2
        # Different matrix exponentiation and ring traversal on every assignment.
        panels = dict(reach.masks(B,rows,table['speed'],table['matched']))
        bulk = dict(bb.bulk_masks(bear,remote,rows))
        results = {}
        for k,tag in enumerate(labels):
            pred = reach.independent(info,z,later.alternative(base,rows,tag))
            err = np.sum((pred-tape['rate'][:44])**2,axis=2)
            for name,mask in {**panels,**bulk}.items():
                results.setdefault(name,[]).append(-np.sum(err[mask])/6)
        for name,v in results.items():
            data = row if name in panels else maps['controls'][key]
            np.testing.assert_allclose(np.array(v)-v[0],data['tests'][name]['scores'],
                                       atol=1.e-5,rtol=1.e-8)
        x.append(np.array(results['0.5'])-results['0.5'][word])
    assert np.sum(np.array([sum(q) for q in product(*x)])>=-1.e-8)==1
    assert maps['all']['0.5']['tail']==1
    assert table['all']['distant']['tail']==1
    assert reach.reach(0.,7,20)==20
    assert reach.reach(np.log(2),7,20)==pytest.approx((2.**-7-2.**-27)/np.log(2))


def test_single_receiver_ranks():
    from .choice_view import panels
    from .local_choices import pooled
    data = json.loads((HERE/'local_choices.json').read_bytes())
    shown = panels()
    assert shown.keys()==data.keys()
    assert [len(row['pulses']) for row in shown.values()]==[6,6,6,4]
    results = pooled(data)
    assert results['shared']['total']==2**22
    assert [results[k]['tail'] for k in ['shared','0','319']]==[1,1524,2**22]
    for key,row in data.items():
        info,tape,_,j,_,_,_,B = packet(key)
        rows = [r for r in later.verified(info,tape)[1] if 8<=r[0]+1<=22]
        _,bearings,remote = bb.test_map(info,B,rows)
        mask = dict(bb.bulk_masks(bearings,remote,rows))['0.5']
        assert row['truth']==sum(b<<i for i,(_,_,b) in enumerate(rows[:6]))
        for who in [0,319]:
            keep = np.array(info['faces'][who])
            local = row['readings'][str(who)]
            assert local['n']==mask[:,keep].sum()
            assert set(local['corners'])==set(keep[mask[:,keep].any(axis=0)])
