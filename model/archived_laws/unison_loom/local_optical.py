"""Limit optical shrinkage without using later gauge trajectories."""
from collections import deque
import json
import numpy as np
from scipy.stats import norm
from flint import ctx

from . import local_rate_rank as proof
from .impulse_order import orientation
from .latency import packet
from .law import HERE,BOOKINGS

START = .01
TAIL = .04
ROWS = 90
CUT = float(norm.isf(TAIL/ROWS))
MENU = ('all','better','home0')
FRACTIONS = (2,4,8)


def first_force(key):
    """Lower magnitude bounds, with sign, conditional on the recorded pulses."""
    with ctx.workprec(proof.BITS):
        m,U,_,_ = proof.initial(key)
        result = np.zeros(m.corners)
        for f,_,_,steps in proof.rings(m,U):
            w = proof.support.eye(5)
            for x in steps:
                w = x*w
            z = (2*sum(w[i,i] for i in range(3))-3*(w[3,3]+w[4,4])).imag/5
            if not abs(z)>0:
                raise ValueError('unresolved first force')
            low = np.nextafter(float(abs(z).lower()),0.)
            if not 0<low or not abs(z)>float(low):
                raise ArithmeticError('bad outward rounding')
            result[f] = low if z>0 else -low
    return result


def routes(C,z):
    """Path with end signs fixed only by preparation, before closing errors."""
    s = orientation(C)
    D = C*s
    x = np.sign(z*s)
    if set(x)!={-1,1}:
        raise ValueError('no opposite sign')
    near = [[] for _ in x]
    for e,(i,j) in enumerate(zip(D.argmax(1),D.argmin(1),strict=True)):
        near[i].append((j,e,1))
        near[j].append((i,e,-1))
    path = np.zeros((len(x),len(D)),int)
    other = []
    for f in range(len(x)):
        seen = {f}
        todo = deque([(f,[])])
        while todo:
            g,steps = todo.popleft()
            if x[g]!=x[f]:
                other.append(int(g))
                for e,d in steps:
                    path[f,e] = d*x[f]
                break
            for h,e,d in near[g]:
                if h not in seen:
                    seen.add(h)
                    todo.append((h,steps+[(e,d)]))
        else:
            raise ValueError('no path')
    goal = np.eye(len(x),dtype=int)+np.eye(len(x),dtype=int)[other]
    np.testing.assert_array_equal(path@C,goal*np.sign(z))
    return path,other


def calibrate(B,z,j,c,count):
    C = np.sign(B)
    scale = 6/np.abs(C).sum(0)
    np.testing.assert_allclose(B,C*scale,rtol=1.e-14,atol=0.)
    path,other = routes(C,z)
    length = abs(path).sum(1)
    estimate = path@(j-c)
    margin = norm.isf(START/count)*np.sqrt(3*length)
    upper = (np.maximum(0.,estimate+margin)+1.e-10)/(scale*abs(z))
    return upper,dict(opposite=other,length=length.tolist(),signed=z.tolist(),
                      upper=upper.tolist(),estimate=estimate.tolist())


def measure(data,upper,mode,fraction):
    info,_,_,j,o,c,_,B = data
    keep = np.ones(len(B),bool)
    if mode=='home0':
        keep = np.sum(abs(B[:,info['faces'][0]])>0,axis=1)==2
        if keep.sum()!=3:
            raise ValueError('bad contact set')
    if mode=='better':
        keep = ~np.any(B[:,upper>np.median(upper)]!=0,axis=1)
    k = len(j)-1
    start = k-k//fraction
    # Within one seam, contrast closing deviations from a constant
    # against independent openings. Centre again to eliminate roundoff.
    current = np.cumsum(j[:k,keep],axis=0)[start:]
    guide = c[start:k,keep]-current
    test = o[start+1:k+1,keep]-current
    w = guide-guide.mean(0) if len(guide) else guide
    tail = np.zeros(k)
    if k-start>1:
        later = w[::-1].cumsum(0)[::-1][1:]
        tail[start+1:] = (12/5)*(np.abs(later@B[keep])@upper)
    return (float(np.sum(w*test)),float(3*np.sum(w*w)),tail,int(test.size),
            int(keep.sum()))


def combine(rows):
    tail = np.zeros(max(len(r[2]) for r in rows))
    for r in rows:
        tail[:len(r[2])] += r[2]
    return sum(r[0] for r in rows),sum(r[1] for r in rows),tail, \
        sum(r[3] for r in rows),sum(r[4] for r in rows)


def evaluate(row,gamma):
    score,var,tail,n,edges = row
    out = dict(readings=n,seams=edges)
    if var==0:
        return out
    observed = score/np.sqrt(var)
    ages = np.arange(len(tail))
    weights = tail/np.sqrt(var)

    def bound(g):
        return float(weights@np.exp(-ages*g))

    out.update(z=observed,steady=bound(0.),slow=bound(np.log(11/9)/13),
               modular=bound(gamma),reverse=-observed-bound(gamma),limit=None)
    required = observed-CUT-1.e-7
    if required>0:
        lo,hi = 0.,1.
        while bound(hi)>required:
            hi *= 2
        for _ in range(60):
            middle = (lo+hi)/2
            if bound(middle)>required:
                lo = middle
            else:
                hi = middle
        out.update(limit=hi+1.e-8,ratio=required/bound(gamma))
    return out


def run():
    keys = [f'L{l}-{s}' for l,s in BOOKINGS]
    data = {k:packet(k) for k in keys}
    count = sum(row[-1].shape[1] for row in data.values())
    theta = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    gamma = 2*np.pi*theta/np.log(3)
    doc = dict(corners=count,initial_z=norm.isf(START/count),cut=CUT,
               gamma=gamma,initial={},records={})
    caps = {}
    for key,(_,_,_,j,o,c,_,B) in data.items():
        caps[key],doc['initial'][key] = calibrate(B,first_force(key),j[0],c[0],count)
    for mode in MENU:
        for fraction in FRACTIONS:
            tag = f'{mode}_{fraction}'
            rows = {k:measure(v,caps[k],mode,fraction) for k,v in data.items()}
            for level in ('L1','L2'):
                rows[level] = combine([rows[k] for k in data if k.startswith(level)])
            doc['records'][tag] = {k:evaluate(row,gamma) for k,row in rows.items()}
    if sum(len(v) for v in doc['records'].values())!=ROWS:
        raise ArithmeticError('panel count')
    return doc


if __name__=='__main__':
    result = run()
    print(result['records']['all_2']['L2'])
    (HERE/'local_optical.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
