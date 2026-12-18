"""Uniform bounds for a common oscillator frequency and a continuum of growth rates."""
from math import log, pi
import json

import numpy as np

from .travel import RATE, KEYS, HERE, cf, return_clock, free
from .travel_rates import clock


def data():
    return np.concatenate([return_clock.read(k,RATE)[0] for k in KEYS])


def integrals(d,v,g):
    j = np.arange(52)
    z = v**2*np.exp(2*j*g)
    r = np.sqrt(1-z)
    dr = -j*z/r
    ddr = -j*j*z*(2-z)/r**3
    arr = np.column_stack([r,dr,ddr])
    sums = np.vstack([np.zeros(3),np.cumsum(arr,axis=0)])
    return (sums[d['write']]-sums[d['write']-d['age']]).T


def envelope(d,ga,gb,v=.8,cut=log(20.)):
    g = (ga+gb)/2
    h = (gb-ga)/2
    F,F1,_ = integrals(d,v,g)
    high = abs(integrals(d,v,gb))
    base = np.where(d['plus'],d['offset'],1-d['offset'])+1.e-7
    C = np.where(d['plus'],d['cross'],-d['cross'])
    ref = cf.score(d,RATE)
    floor = np.inf
    best = np.inf
    half = pi/128
    centres = (2*np.arange(128)+1)*half
    for _ in range(19):
        z = C*np.exp(-1j*np.outer(centres,F))
        p = base+z.real
        if p.min()<=0:
            raise ValueError('indeterminate log probability')
        loss = ref-np.log(p).sum(1)
        best = min(best,float(loss.min()))
        w = centres[:,None]
        # Bound the phase remainder apart from the two linear terms.
        rem = half*h*high[1]+w*(.5*h*h*high[2])
        excursion = half*F+w*h*abs(F1)+rem
        slope = z.imag/p
        bonus = (half*abs(slope@F)+h*centres*abs(slope@F1)
                 +((abs(slope)*rem)+(abs(C)/p)*excursion**2/2).sum(1))
        lower = loss-bonus-1.e-7
        if best<=cut:
            return dict(rejected=False,centre=best)
        ok = lower<=cut
        floor = min(floor,float(lower[~ok].min(initial=np.inf)))
        if not ok.any():
            return dict(rejected=True,floor=floor,centre=best)
        if half<1.e-5 or sum(ok)>128:
            break
        half /= 2
        centres = np.r_[centres[ok]-half,centres[ok]+half]
    return dict(rejected=False,centre=best)


def upper(d):
    # Cover the upper tail with adjacent intervals. An unclassified
    # interval is retained along with everything below it.
    cap = -log(.999)
    right = cap
    width = cap/16
    intervals = []
    while right>0 and width>=cap/8192:
        left = max(0.,right-width)
        result = envelope(d,left,right)
        if result['rejected']:
            intervals.append(dict(lo=left,hi=right,**result))
            right = left
        else:
            width /= 2
    return dict(retain_through=right,cap=cap,removed=intervals)


def forecast(d,v,q):
    phi = clock(d,v,q)
    train = d['write']<=24
    w = free(d[train],phi[train])['theta']
    logp = lambda p:np.log(np.where(d['plus'],p,1-p))
    a = logp(cf.plus(d,d['age']*RATE))
    b = logp(cf.plus(d,phi*w))
    c = logp(cf.plus(d,phi*RATE/np.sqrt(1-v*v)))
    later = ~train
    before = d['write']-d['age']<24
    result = {}
    for name,k in [('after',later),('cross',later&before),('fresh',later&~before),('early',train)]:
        result[name] = dict(n=int(k.sum()),fixed=float((a-c)[k].sum()),
                            early_rate=float((a-b)[k].sum()))
    return dict(omega=w,panels=result)


def run():
    d = data()
    results = {name:forecast(d,.8,q) for name,q in [('steady',1.),('slow',.9999),('growth',.999)]}
    for n,v in results.items():
        print(n,v['omega'],v['panels'],flush=True)
    results['profile'] = upper(d)
    p = results['profile']
    print('profile',p['retain_through'],len(p['removed']))
    return results


if __name__=='__main__':
    (HERE/'travel_profile.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
