"""Can even three exact circulations distinguish every uncertain transfer?"""
from fractions import Fraction
import json
import numpy as np

from . import polarity_region as region
from .law import HERE,BOOKINGS
from .latency import packet


def contrasts(R,h):
    _,edges,law = R.count(h)
    C = R.d.C[edges][:,R.faces[h]].astype(int)
    actual = R.d.gains[1,edges].astype(int)
    target = tuple(actual@C)
    groups = {}
    for v,w in law.items():
        n = tuple(np.array(v)@C)
        groups.setdefault(n,[]).append((np.array(v,dtype=object),w))
    total = sum(law.values())
    hidden = Fraction(0)
    witness = None
    for n,rows in groups.items():
        weight = sum(w for _,w in rows)
        s = sum(v*w for v,w in rows)
        hidden += Fraction(sum(w*(v@v) for v,w in rows)*weight-s@s,12*weight*total)
        if n==target:
            a = actual-s.astype(float)/weight
            if len(rows)>1:
                other = next(v for v,_ in rows if np.any(v!=actual))
                witness = dict(home=h,edges=list(map(int,edges)),actual=actual.tolist(),
                               alternative=other.tolist(),n=list(map(int,n)))
    if abs(a@C).max()>1.e-10:
        raise ValueError('changed a measured circulation')
    return edges,a,hidden,witness


def run():
    result = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        R = region.Region(key)
        *_,o,c,z,B = packet(key)
        estimate = (o[2]+c[1]-o[1]-c[0])/2+B@z[1]/3
        W = np.zeros(len(B))
        signal = Fraction(0)
        real = 0.
        u = dict(homes=0,unresolved=0,observed_ambiguous=0)
        examples = []
        for h in range(R.d.mesh.n):
            if R.admission(h):
                edges,a,value,pair = contrasts(R,h)
                signal += value
                real += float(a@a)/12
                W[edges] += a/12
                u['homes'] += 1
                u['unresolved'] += int(value>0)
                u['observed_ambiguous'] += int(pair is not None)
                if pair and (not examples or h in [4,31,67]):
                    examples.append(pair)
        # A weighted score for the actual residual, with its conditional
        # mean subtracted from both the prediction and the electric detector.
        u.update(conditional=float(signal),realized=real,
                 electric=real+float(W@(estimate-R.d.gains[1])),
                 variance=float(3*(W@W)+39/225*np.sum((W@B)**2)))
        result[key] = dict(totals=u,examples=examples)
    for level in ['L1','L2']:
        entries = [v['totals'] for k,v in result.items() if k.startswith(level+'-')]
        result[level] = {k:sum(t[k] for t in entries) for k in entries[0]}
        print(level,result[level])
    return result


if __name__=='__main__':
    (HERE/'polarity_null.json').write_text(json.dumps(run(),indent=2)+'\n')
