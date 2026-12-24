"""Compare fixed comoving tracks, fixed speed, and free motion between appointments."""
from math import log,sqrt

import json
import numpy as np
from scipy.optimize import brentq

from . import travel as tr, travel_chart as chart
from .travel import HERE, KEYS, RATE, cf


def clock(d,v,q):
    # Proper duration in units of a comoving period. The spatial length
    # of each track is a constant v times the first optical budget.
    speed = v/q**np.arange(int(d['write'].max()))
    if speed.max()>=1.:
        raise ValueError('insufficient time')
    total = np.r_[0.,np.cumsum(np.sqrt(1-speed**2))]
    return total[d['write']]-total[d['write']-d['age']]


def supported(T,p,d,v,q,first):
    # All periods must support the actual positions as well as the full
    # hand tracks in the initial length unit. Test every boundary pair.
    b = first*q**np.arange(T)
    opp = chart.pairing()
    R = np.linalg.norm(p[:320,:3]-p[opp,:3],axis=1).min()
    out = dict(first_fast=None,first_close=None,arrows=True)
    fast = np.flatnonzero(b<=v*first)
    close = np.flatnonzero(b[:-1]+b[1:]>=R)
    if len(fast):
        out['first_fast'] = int(fast[0]+1)
    if len(close):
        out['first_close'] = int(close[0]+2)
    for kind,links in tr.ev.edges(d).items():
        i,j,t = links.T
        dt = t+p[j,3]-p[i,3]
        distance = np.linalg.norm(p[j,:3]-p[i,:3],axis=1)
        if np.any(distance>=dt*(v*first if kind=='hands' else b.min())):
            out['arrows'] = False
    return out


def read():
    raw = json.loads((HERE/'travel_chart.json').read_bytes())
    data,geo,conditions = [],[],{}
    cases = dict(rest=(.8,1.,1.),growing=(.8,.999,1.),contracting=(.8,1.001,1.),
                 fast=(.96,1.,1.),fast_contraction=(.96,1.001,.845),
                 fast_growth=(.96,.999,1.),slow_growth=(.8,.9999,1.))
    for k in KEYS:
        d,arrows,legs,signs,swaps,obs = tr.prep(k)
        sites = np.array(raw[k]['sites'],dtype=np.int64)
        chart.certify(d,sites)
        p = sites/chart.U
        data.append(obs)
        conditions[k] = {name:supported(len(d.stock),p,d,*args) for name,args in cases.items()}
        # Original geometric alternative on the new sites and slot fractions.
        g = []
        for q,b in [(1.,1.),(.999,1.),(1.001,.845)]:
            u = []
            for t in range(len(d.stock)):
                x = p.copy()
                tick = b*q**t
                x[:,3] *= tick
                u.append(tr.durations(x,arrows,1,q,tick)[0])
            g.append(tr.sum_legs(np.array(u),legs[:len(obs)]))
        geo.append(np.array(g).T)
    return np.concatenate(data),np.concatenate(geo),cases,conditions


def panels(d):
    return dict(all=np.ones(len(d),bool),early=d['write']<=24,
                late=d['write']-d['age']>=24,zero=d['origin']==0,
                stay=d['stay'],raw=(d['write']==1)|d['stay'])


def compare(d,ages,v):
    theta = RATE/sqrt(1-v*v)
    scaled = ages*theta
    ref = cf.score(d,RATE)
    p = cf.plus(d,scaled)
    q = cf.plus(d,RATE*d['age'])
    plus = d['plus']
    gains = np.log(np.where(plus,q,1-q))-np.log(np.where(plus,p,1-p))
    # Conditional expected loss and noise, if the L1 clock were exact.
    delta = np.log(q/p)
    other = np.log((1-q)/(1-p))
    expected = np.sum(q*delta+(1-q)*other)
    sd = np.sqrt(np.sum(q*(1-q)*(delta-other)**2))
    if abs(ref-np.log(np.where(plus,p,1-p)).sum()-sum(gains))>1.e-8:
        raise ArithmeticError('sign score')
    return dict(n=len(d),gain=float(sum(gains)),expected=float(expected),sd=float(sd),
                open_rate=theta,free=tr.free(d,ages))


def run():
    d,geo,cases,conditions = read()
    masks = panels(d)
    out = dict(conditions=conditions,theta=RATE,tracks={},direct={})
    for j,name in enumerate(['steady','growing','contracting']):
        c = tr.score(d,geo[:,j])
        out['direct'][name] = c
        print(name,'direct',c['fixed'],c['free']['lower'],flush=True)
    for name,(v,q,first) in cases.items():
        last = min(52,int(np.ceil(log(v)/log(q)))) if q<1 else 52
        # The diagnostic prefix for a superluminal continuation carries no
        # claim about all writes in the sphere.
        valid = d['write']<=last
        results = {}
        for tag,sel in masks.items():
            u = d[sel&valid]
            ages = clock(u,v,q)
            results[tag] = compare(u,ages,v)
        out['tracks'][name] = dict(v=v,q=q,first=first,last=last,scores=results)
        print(name,last,[(k,r['n'],round(r['gain'],4),round(r['free']['lower'],3))
                         for k,r in results.items()],flush=True)
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'travel_rates.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
