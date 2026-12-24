"""Independent slot reader, interval constraints, calibrated force and sky controls."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json

import numpy as np

from ..chime import sphere
from ..unison_weave.continuity import endpoints
from . import flight as f, bearings as b

FILES = [f'L{l}-{s}' for l,s in f.BOOKINGS]
LOG = json.loads((f.HERE/'flight.json').read_bytes())
SKY = json.loads((f.HERE/'bearings.json').read_bytes())


def local(key):
    """Walk just one holder at a time to the next sample. Never order other gates."""
    info,tape,signs,*_ = f.packet(key)
    n = len(signs.T)
    peers = info['partners']
    edge = endpoints(info)[0].tolist()
    w = sphere._codes(info).astype(int).reshape(n,-1,3).tolist()
    starts = [info['initial_loads']]+[[w[h][t][-1]//3%3 for h in range(n)] for t in range(len(signs))]
    paths = []
    for start,loads in enumerate(starts):
        for origin,load in enumerate(loads):
            if load==1:
                continue
            h = origin
            steps = [h]
            events = []
            for t in range(start,len(signs)):
                slot = 0
                part = []
                while slot<3:
                    code = w[h][t][slot]
                    assert code//27==load
                    if code//9%3!=1:
                        break
                    k = peers[h][slot]
                    other = peers[k].index(h)
                    new = h if code//3%3==load else k
                    assert w[k][t][other]//9%3==load
                    part.append((t+1,edge[h][slot],h,k,new))
                    slot = (other if new==k else slot)+1
                    h = new
                if slot<3:
                    break
                assert starts[t+1][h]==load
                starts[t+1][h] = 1
                steps.append(h)
                events.extend(part)
            paths.append(dict(start=start,kind=load-1,at=steps,contacts=events))
    return paths


def test_agreement_and_calibration():
    assert sha256((f.HERE/'manifest.json').read_bytes()).hexdigest()==(
        'e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902')
    for key in FILES:
        p = local(key)
        assert f.tracks(key)==f.tracks(key,True)==p
        assert sha256(json.dumps(p).encode()).hexdigest()==LOG[key]['sha256']
        for step in (1,2,4):
            assert f.audit(p,step)==LOG[key]['counts'][str(step)]
        info,tape,_,j,o,c,z,B = f.packet(key)
        # The two possible changes of lower load differ by one.
        # Test optimality by checking the sign of the actual change or its alternative.
        mask = np.zeros_like(j,dtype=bool)
        cost = np.zeros_like(j)
        words = sphere._codes(info).astype(int).reshape(len(info['faces']),-1,3)
        slots,side = endpoints(info)
        for h,k in zip(*np.where(side>0)):
            e = slots[h,k]
            code = words[h,:,k]
            mask[:,e] = (code//27+code//9%3)%2==1
            cost[:,e] = code//3%3-code%3
        for name,field,use in [('opening',o,mask),('previous',c[:-1],mask[1:])]:
            ratio = LOG[key]['response'][name]
            assert np.count_nonzero(use)==ratio['n']
            assert np.sum((field*cost[-len(use):])[use]<0)==ratio['preferred']
        # Direct contrast of independent readings on each complete interval.
        driven = np.zeros_like(j)
        for path in p:
            for t,e,a,partner,dest in path['contacts']:
                if a!=dest:
                    driven[t-1,e] = (1 if dest<a else -1)*path['kind']
        gain = (c-o)*driven
        loop = np.einsum('ij,ik,jk->',driven,z,B)/3
        s = LOG[key]['signals']['all']['move']
        assert np.count_nonzero(driven)==s['n']
        assert abs((gain.sum()+loop)/s['n']-s['estimate'])<1.e-10
        variance = 6*s['n']+13/75*np.sum((B.T@driven.T)**2)
        assert abs(np.sqrt(variance)/s['n']-s['sd'])<1.e-10


def brute(seq,mode):
    if mode=='moving':
        return sum(n>=2 for n in Counter(seq).values())>1
    k = 3 if mode=='comoving' else 4
    return any(w[0]!=w[1] and w[::2]==(w[0],w[0]) and len(set(w[1::2]))==1
               for w in combinations(seq,k))


def test_counting_by_all_partitions():
    for seq in product(range(3),repeat=6):
        for mode in f.MODES:
            cost = [0]
            for i in range(1,len(seq)+1):
                cost.append(min(cost[j]+(j>0) for j in range(i) if not brute(seq[j:i],mode)))
            assert f.cuts(seq,mode)==cost[-1]
            assert (mode in f.words(seq))==brute(seq,mode)


def test_equalities_and_error_budget_without_weighted_shortest_paths():
    # Boolean reachability by cost. Up to four uses of the cap enlargement,
    # including proofs concatenated at an intermediate home.
    paths = [p for key in FILES[4:] for p in local(key)]
    n = 320
    by_cost = [np.eye(n,dtype=bool)]
    for budget in range(1,5):
        ok = by_cost[-1].copy()
        for p in paths:
            seq = np.array(p['at'])
            for i,h in enumerate(seq):
                hits = np.flatnonzero(by_cost[-1][h,seq])
                ok[h,seq[hits.min():hits.max()+1]] = True
        for i in range(1,budget):
            ok |= (by_cost[i].astype(float)@by_cost[budget-i])>0
        by_cost.append(ok|ok.T)
    assert np.all(by_cost[4][221])
    assert not np.any(by_cost[3].all(axis=1))
    assert SKY['L2']['1']['ties']==[list(range(320))]
    assert b.classes(n,paths)['upper']==1
    assert b.width_limits(n,paths)==SKY['L2']['width']
    for key in FILES:
        paths = local(key)
        n = len(b.chart(key)[0])
        d = b.distances(n,paths)
        groups = sorted(set(tuple(np.flatnonzero(row<10**6)) for row in d))
        assert [list(g) for g in groups if len(g)>1]==SKY[key]['1']['rays']['ties']
        assert b.support(key)==SKY[key]['support']
        assert b.support(key)['spare']>0


def test_sky_planes_and_released_controls():
    for key in FILES:
        sky,width = b.chart(key)
        assert width< (21 if len(sky)==80 else 11)
        for step in (1,2,4):
            r = SKY[key][str(step)]['angles']['strongest']
            if r is None or r['degrees']<1.e-6:
                continue
            plane = np.array(r['plane'])
            assert abs(np.linalg.norm(plane)-1)<1.e-10
            p = local(key)[r['path']]
            assert [p['at'][w-p['start']] for w in r['writes']]==r['homes']
            a,y,c = sky[r['homes']]@plane
            expected = min(a,-y,c)
            assert abs(np.sin(np.radians(r['degrees']))-expected)<1.e-10
        if key.startswith('L2'):
            saved = SKY[key]['1']['angles']
            check = b.certificates(local(key),sky,1)
            assert saved['bounds']==check['bounds'] and saved['eligible']==check['eligible']
            assert abs(saved['strongest']['degrees']-check['strongest']['degrees'])<1.e-7
    # Static radial turning point at positive radius, passage through the
    # origin and angular momentum. Time labels are deliberately uneven.
    t = np.array([-1.,.15,1.])
    for x,y in [([.2,0,0],[0,0,0]),([0,0,0],[.2,0,0]),([.1,0,0],[0,.2,0])]:
        ray = np.cosh(t[:,None])*x+np.sinh(t[:,None])*y
        assert b.separator(*b.unit(ray)[:,None,:])[0][0]<1.e-12
    # Two opposed sky readings with an exact return require a right angle.
    h = np.array([[1.,0,0]])
    assert b.separator(h,-h,h)[0][0]==1
    assert 'static' not in f.words([0,1,0])
    assert 'moving' not in f.words([0,1,0])
    assert 'static' in f.words([0,1,0,1])
