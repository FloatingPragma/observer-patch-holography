"""Independent checks from home lists, with no fitting in the verification loop."""
from collections import Counter,deque
import json

import numpy as np
import pytest
from scipy.stats import ncx2

from . import cutoff_events as ev, cutoff_response as response, cutoff_channels as channels
from .cutoff_paths import HERE, KEYS, archive, receive
from .phase_records import read


def doc(name):
    return json.loads((HERE/('cutoff_'+name+'.json')).read_bytes())


def distances(sets):
    rows = []
    for a in range(len(sets)):
        lag = {a:0}
        q = deque([a])
        while q:
            i = q.popleft()
            for j in sets[i]-lag.keys():
                lag[j] = lag[i]+1
                q.append(j)
        rows.append([lag[j] for j in range(len(sets))])
    return np.array(rows)


def orders(info,d):
    sites = [set(f) for f in info['faces']]
    common = [{j for j,g in enumerate(sites) if f&g} for f in sites]
    # Advance the available prefix of each home independently.
    cursor = [0]*320
    turn = [{i} for i in range(320)]
    while min(cursor)<3:
        count = 0
        for i,p in enumerate(info['partners']):
            if cursor[i]==3:
                continue
            j = p[cursor[i]]
            if info['partners'][j][cursor[j]]==i:
                turn[i] = turn[j] = turn[i]|turn[j]
                cursor[i] += 1
                cursor[j] += 1
                count += 1
        assert count
    after = [{j for j,r in enumerate(turn) if i in r} for i in range(320)]
    parallel = [x|y for x,y in zip(after,common)]
    composed = [set.union(*(common[j] for j in x)) for x in after]
    extra = [set.union(*(composed[j] for j in x)) for x in common]
    W,R,B = [np.maximum(1,distances(S)) for S in (parallel,composed,extra)]
    assert np.array_equal(W,channels.wider(d.key))
    assert np.array_equal(R,response.routes(d))
    assert np.array_equal(B,response.routes(d,True))
    return W,R,B


def test_planar_certificate():
    info = receive(HERE/'records'/KEYS[0])[0]
    C = doc('dimension')['certificate']
    opp = C['opposite']
    assert sorted(opp)==list(range(320))
    for i,j in enumerate(opp):
        assert i!=j and opp[j]==i
        assert {opp[k] for k in info['neighbors'][i]}==set(info['neighbors'][j])
    p = C['path']
    assert p[0]==0 and p[-1]==opp[0]
    count = Counter()
    for face in C['cycles']:
        assert len(face)==len(set(face)) in (5,6)
        for i,j in zip(face,face[1:]+face[:1]):
            assert j in info['neighbors'][i]
            count[tuple(sorted([i,j]))] += 1
    for i,j in zip(p,p[1:]):
        assert j in info['neighbors'][i]
        count[tuple(sorted([i,j]))] += 1
        count[tuple(sorted([opp[i],opp[j]]))] += 1
    assert all(k%2==0 for k in count.values())


def intervals(key,T,D,W):
    chart = doc('atlas')
    p = np.array(chart['sites'])
    sq = np.sum((p[:,None]-p)**2,axis=-1)
    assert chart['histories'][key]['stop']==T
    for q in (999,1000,1001):
        # Prefix sums on a common denominator. Test censored misses as well.
        den = 1000**(T-2)
        times = [0]
        for t in range(T-1):
            times.append(times[-1]+q**t*1000**(T-2-t)*chart['unit'])
        exact = 0
        for lag in range(1,int(D.max())+1):
            vals = np.sort(sq[D==lag])
            if not len(vals):
                continue
            for t in range(T-lag):
                assert int(vals[-1])*den**2<=(times[t+lag]-times[t])**2
                prior = (times[t+lag-1]-times[t])**2//den**2
                exact += len(vals)-vals.searchsorted(prior,side='right')
        for lag in range(1,int(W.max())+1):
            closest = int(sq[(W==lag)&(D!=0)].min())
            for t in range(T):
                assert closest*den**2>(times[min(t+lag-1,T-1)]-times[t])**2
        counts = chart['histories'][key]['records'][str(q)]['stats']
        assert exact==counts['exact'] and counts['comparisons']==np.sum(T-D[D>0])


def timetable(info,p):
    # Reconstruct all arrows from the named pairs and face lists.
    sides = sorted({tuple(sorted([f[k-1],f[k]])) for f in info['faces'] for k in range(3)})
    mapping = {}
    arrows = []
    for k,(a,b) in enumerate(sides):
        i,j = [h for h,f in enumerate(info['faces']) if a in f and b in f]
        mapping[i,j] = mapping[j,i] = k+320
        for f in (a,b):
            arrows.extend([(800+f,320+k,0),(320+k,800+f,1)])
        arrows.append((i,j,1))
    for i,v in enumerate(info['partners']):
        a,b,c = [mapping[i,j] for j in v]
        arrows.extend([(i,a,0),(a,b,0),(b,c,0),(c,i,1)])
        arrows.extend((800+f,i,1) for f in info['faces'][i])
    # Exact conformal light cones in two inertial frames.
    assert len(arrows)==4640
    for i,j,t in arrows:
        x,y,z,w = map(int,p[j]-p[i])
        w += 840000*t
        gap = w*w-x*x-y*y-z*z
        assert gap>0 and w>0
        u = x+2*y+2*z-9*w
        a,b,c,v = 36*x+u,36*y+2*u,36*z+2*u,45*w-9*(u+9*w)
        assert v>0 and v*v-a*a-b*b-c*c==36**2*gap


@pytest.mark.parametrize('key',KEYS)
def test_active_journals_and_light_cones(key):
    info = receive(HERE/'records'/key)[0]
    d = read(key)
    y,D,chain = archive(key)
    assert np.array_equal(chain[0][:,0],np.arange(320))
    assert np.array_equal(D,distances([set(r.tolist()) for r in chain[0]]))
    W,R,B = orders(info,d)
    intervals(key,len(y),D,W)
    dim = doc('dimension')
    opposite = np.array(dim['certificate']['opposite'])
    for i,j,x,z in dim['histories'][key]['rows']:
        assert D[i,x]==D[j,z]==1 and min(W[x,j],W[z,i])>=5
        assert j==opposite[i] and R[i,j]>=3
    arms = dim['narrow']['arms']
    for i,j,x in arms:
        assert D[i,x]==1 and D[x,j]>=21 and len(y)>=35
        assert all(D[k,i]==11 for k,*_ in arms if k not in (i,j))
    data = doc('events')[key]
    p = np.array(data['sites'],dtype=np.int64)
    assert len(y)<=165 and all(840000*1000**164<=a*q**164<=1000000*1000**164
                               for a,q in [(1000000,999),(840000,1001)])
    assert np.all(np.sum((p[:320,:3]-p[opposite,:3])**2,axis=1)>2000000**2)
    assert ev.certify(d,opposite,p)['links']==data['links']
    timetable(info,p)
    bad = p.copy()
    bad[320,3] = 0
    with pytest.raises(ValueError):
        ev.certify(d,opposite,bad)
    docs = doc('response')['histories'][key]
    for kind,table in [('composed',R),('extra',B)]:
        for s in docs[kind]['signed']:
            for (i,t),(j,u),miss in s['checks']:
                assert y[t-1,i] and D[i,j]==u-t and u<=len(y)
                if miss:
                    assert miss[1]-t<table[i,miss[0]]
    assert ev.certify(d,opposite,p)['shortcuts']==np.sum((R==1)&(R.T>2))


def test_distant_detector_changes():
    data = doc('response')
    coords = np.array(doc('atlas')['sites'])/100000
    powers,changes = [],[]
    for key in KEYS:
        d = read(key)
        faces = receive(HERE/'records'/key)[0]['faces']
        rows = data['histories'][key]['meters']['rows']
        assert len({(z['write'],z['corner']) for z in rows})==len(rows)
        for z in rows:
            t,f,e = z['write'],z['corner'],z['seam']
            # Maximum two-period budget in the favourable clock, for either period.
            sites = coords[[f in row for row in faces]]
            near = np.linalg.norm(sites[:,None]-coords[d.mesh.pair[e]],axis=-1).min()
            assert abs(near-z['near'])<1.e-10
            if near<=1.001**(t-2)*2.001+1.e-6:
                continue
            # Single flip, scalar replay by ordered visits.
            loads = d.stock[t-1].tolist()
            diff = 0
            for layer in d.mesh.visits:
                for k in layer:
                    i,j = d.mesh.pair[k]
                    total = loads[i]+loads[j]
                    a = (total+(bool(d.offers[t-1,k])!=(e==k)))//2
                    diff += (a-loads[i]-d.gains[t-1,k])*d.C[k,f]
                    loads[i],loads[j] = a,total-a
            assert diff==z['change']!=0 and 0 in loads and 2 in loads
            changes.append(diff)
            powers.append((abs(d.triplet[t,f])**2+abs(d.doublet[t,f])**2)/3)
    saved = data['meter_bounds']['frozen-2-near']
    assert len(changes)==saved['unique']==90
    assert abs(sum(powers)-saved['power'])<1.e-8
    n = np.array(changes)
    v = np.sort(np.minimum(13,.0025/np.minimum(np.sin(n/18)**2,np.sin(n/12)**2)))/3
    tails = [ncx2.sf(sum(powers),4*len(v),sum(v[k:])+13*k/3) for k in range(len(v))]
    assert tails[20]<.0025<=tails[21] and saved['lower_count']==21
