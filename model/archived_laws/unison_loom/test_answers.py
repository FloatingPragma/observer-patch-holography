"""Parallel exact four-case replay via ternary bit masks and independent timing tests."""
from collections import defaultdict
from functools import reduce
from operator import or_
import json
import numpy as np
from scipy.optimize import minimize_scalar, linprog

from . import answers as a
from .test_moments import compare


def file():
    return json.loads((a.HERE/'answers.json').read_text())


def test_report():
    compare(a.collect(), file())


def parallel(key, returns):
    """Use one bit per world and two masks per home, no path differences."""
    info,tape,*_ = a.load_signal.packet(key)
    mesh = a.reader.layout(info)
    initial = info['initial_loads']
    flip = defaultdict(int)
    checks = defaultdict(list)
    required = defaultdict(int)
    all_worlds = (1 << (4*len(returns)))-1
    # World digits in binary count A and C in that order.
    for i,r in enumerate(returns):
        mask = 15 << (4*i)
        launch,reach,gate,end = map(tuple,r['moves'])
        flip[launch] |= 3 << (4*i)
        flip[gate] |= 5 << (4*i)
        for t in range(1,end[0]):
            required[t] |= mask
        for addr,home,bits in [(reach,r['relay'],12),(gate,r['relay'],12),
                               (end,r['sender'],8)]:
            checks[addr].append((home,addr==gate,r['kind'],mask,bits << (4*i)))
    low = [all_worlds if h==0 else 0 for h in initial]
    high = [all_worlds if h==2 else 0 for h in initial]
    pairs = mesh.pair.tolist()
    order = np.concatenate(mesh.visits).tolist()
    for t, wins in enumerate((tape['lo']>tape['hi']).tolist(),1):
        for e in order:
            i,j = pairs[e]
            for home,own,kind,mask,expected in checks.get((t,e),[]):
                other = i+j-home
                subject,blank = (home,other) if own else (other,home)
                assert not (low[blank]|high[blank]) & mask
                assert low[subject] & mask == (expected if kind<0 else 0)
                assert high[subject] & mask == (expected if kind>0 else 0)
            win = (all_worlds if wins[e] else 0) ^ flip.get((t,e),0)
            # Endpoints both empty or both full stay that way. A sole
            # vacancy goes to the loser and a sole double to the winner.
            l0,l2,r0,r2 = low[i],high[i],low[j],high[j]
            zero = (l0^r0) & ~(l2|r2)
            two = (l2^r2) & ~(l0|r0)
            low[i],low[j] = (l0&r0)|(zero&~win),(l0&r0)|(zero&win)
            high[i],high[j] = (l2&r2)|(two&win),(l2&r2)|(two&~win)
        assert required[t] & ~(reduce(or_,low)&reduce(or_,high)) == 0


def test_every_gate():
    for key,row in file()['records'].items():
        parallel(key,row['chosen'])


def test_ring_and_flexible_clock():
    ring = file()['records']['L2-6093']['ring']
    v = a.load_signal.Visits('L2-6093', True)
    assert a.ring(v)==ring
    assert ring['gaps']==[12,11,10,9,8,7]
    for r in ring['trips']:
        assert len(r['cases'])==32
        assert all(c['incoming']==[1,1+(c['toggle']==0)] for c in r['cases'])
    # Independent feasibility problem. Six arbitrary periods, twelve
    # independent endpoint phases. Maximize the minimum of 12 durations.
    rows = []
    idx = {h:j for j,h in enumerate(ring['trips'][0]['path'][:-1])}
    for trip in ring['trips']:
        for i,(w,e) in enumerate(trip['moves']):
            t = np.zeros(19)
            t[-1] = 1
            for h,s in zip(trip['path'][i:i+2],[1,-1]):
                t[idx[h]] += s*w
                slot = sorted(edge for _,edge in trip['moves']
                              if h in v.pair[v.edge.index(edge)]).index(e)
                t[6+2*(idx[h])+slot] += s
            rows.append(t)
    sol = linprog(-np.eye(19)[-1], A_ub=rows, b_ub=np.zeros(12),
                  bounds=[(.1,10)]*6+[(None,None)]*13)
    assert sol.success and abs(sol.fun)<1.e-9
    # Releasing the last condition restores freedom on a path.
    relaxed = linprog(-np.eye(19)[-1], A_ub=rows[:-1], b_ub=np.zeros(11),
                      bounds=[(.1,10)]*6+[(None,None)]*13)
    assert relaxed.success and relaxed.fun < -.1


def test_shell_and_appointments():
    for key,row in file()['records'].items():
        info, raw = a.moment_map.delivery(key)
        mesh = a.reader.layout(info)
        x = a.moment_map.bearings(info)
        x[0] = 0.
        a1 = row['placement']
        for rate,result in a1['charts'].items():
            h = float(rate)
            for stage, edges in enumerate(mesh.visits):
                t = np.arange(len(raw))+(stage+.25)/a1['stages']
                s = t+.5/a1['stages']
                reach = (np.exp(-h*t)-np.exp(-h*s))/h if h else s-t
                d = np.linalg.norm(x[mesh.pair[edges,0]]-x[mesh.pair[edges,1]],axis=1)
                assert reach.min() > np.max(d)*result['radius']
        for pair in row['anchored']:
            m,n = pair['m'],pair['n']
            f = lambda h: (np.exp(-h*(m+n))-np.exp(-h*m))/(2*pair['chord'])
            check = minimize_scalar(f, bounds=(0.,2.),method='bounded')
            np.testing.assert_allclose(-check.fun,pair['steady'],rtol=1.e-6)


def test_blind_and_control():
    for key,row in file()['records'].items():
        info,tape,_,_,o,c,*_ = a.load_signal.packet(key)
        # Signed endpoint sums without incidence multiplication.
        slots,polarities = a.balance.endpoints(info)
        data = (np.vstack([o[1:],c[-1:]])+c)/2
        y = (data[:,slots]*polarities).sum(axis=2)
        doubled = np.vstack([y[:-1],y])
        call = np.sign(doubled.mean(0))*(np.abs(doubled.mean(0))>.5)
        truth = 1-np.array(info['initial_loads'])
        table = np.histogram2d(truth,call,bins=np.arange(-1.5,2.))[0]
        np.testing.assert_array_equal(table,row['blind'])
        for pair in row['anchored']:
            for home in pair['homes']:
                mask = np.ones(len(c),bool)
                for r in pair['trips']:
                    start,end = r['moves'][0][0],r['moves'][-1][0]
                    mask[max(0,start-2):end] = False
                k = home['home']
                words = np.r_[o[1:,slots[k]][mask[:-1]], c[:,slots[k]][mask]]
                np.testing.assert_allclose(words.mean(0)@polarities[k],home['blind']['mean'])
