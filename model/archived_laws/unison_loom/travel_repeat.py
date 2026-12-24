"""Which phase alternatives remain in the conditional observer experiment?"""
from collections import defaultdict
from math import pi

import numpy as np
import json

from . import travel as tr
from .travel import HERE, KEYS

# One branch of the oscillator. These tolerance checks cover the declared
# phase and a neighbourhood of the L1 estimate without estimating it again.
LOW,HIGH = .50,.55
PAD = .001
MIN = 1.e-4


def calibration(d):
    # Two linearly independent rows measuring the same pair of labels can
    # recover the phase difference on that pair in the probability law.
    groups = defaultdict(list)
    for i,r in enumerate(d):
        groups[int(r['write']-r['age']),int(r['write'])].append(i)
    n = int(d['write'].max())
    edges = []
    for (a,b),rows in groups.items():
        if len(rows)<2:
            continue
        z = d['cross'][rows]
        m = np.abs((z[:,None]*z.conj()).imag)
        i,j = np.unravel_index(int(m.argmax()),m.shape)
        if m[i,j]>MIN:
            edges.append([a,b,rows[i],rows[j],float(m[i,j])])
    seen = {0}
    tree = []
    while True:
        options = [r for r in edges if (r[0] in seen)!=(r[1] in seen)]
        if not options:
            break
        e = max(options,key=lambda r:r[-1])
        tree.append(e)
        seen.update(e[:2])
    return dict(last=n,reachable=len(seen),missing=sorted(set(range(n+1))-seen),
                total=len(edges),tree=tree)


def witness(c,low=LOW,high=HIGH,pad=PAD):
    # Intervals enclose the two branches for each experiment. Retain overly
    # generous independent angles in these ranges, except for counting
    # occurrences of the common reference. Discard wraps, never clip them.
    if min(abs(c))<=MIN:
        return False
    ref = (low-pad,high+pad)
    mid = (high+low)/2
    width = (high-low)/2+pad
    alt = (2*np.angle(c)-mid)%(2*pi)
    if np.any((alt<=width)|(alt>=2*pi-width)):
        return False
    intervals = [[ref,(a-width,a+width)] for a in alt]
    for sign in [1,-1]:
        # Could a weakly ordered list use at most one copy of the reference?
        for main in range(-1,len(c)):
            last = -np.inf
            for i,ab in enumerate(intervals):
                lo,hi = ab[int(i!=main)]
                if sign==-1:
                    lo,hi = -hi,-lo
                last = max(lo,last)
                if last>hi:
                    break
            else:
                return False
    return True


def repeat(key,arrows,legs,obs):
    by_path = defaultdict(list)
    for i,row in enumerate(obs):
        if row['age']==1 and row['origin']!=row['end']:
            path = tuple(int(a%len(arrows)) for a in legs[i])
            by_path[path].append(i)
    out = []
    for path,idx in by_path.items():
        if len(idx)<3:
            continue
        d = obs[idx]
        if not witness(d['cross']):
            continue
        records = []
        for i,r in zip(idx,d):
            c = r['cross']
            records.append([i,int(r['write']),int(r['plus']),float(r['offset']),
                            float(c.real),float(c.imag)])
        out.append(dict(origin=int(d[0]['origin']),end=int(d[0]['end']),
                        path=[int(arrows[path[0],0])]+[int(arrows[e,1]) for e in path],
                        rows=records))
    return dict(total=len(by_path),triples=sum(len(v)>=3 for v in by_path.values()),trips=out)


def run():
    out = {}
    groups = []
    for key in KEYS:
        d,arrows,legs,signs,swaps,obs = tr.prep(key)
        groups.append(obs)
        c = calibration(obs)
        r = repeat(key,arrows,legs,obs)
        out[key] = dict(tree=c,repeat=r)
        print(key,c['missing'],r['total'],r['triples'],len(r['trips']),
              sum(len(t['rows']) for t in r['trips']),flush=True)
    out['common'] = calibration(np.concatenate(groups))
    print('common',out['common']['missing'],min(e[-1] for e in out['common']['tree']))
    return out


if __name__=='__main__':
    (HERE/'travel_repeat.json').write_text(json.dumps(run(),separators=(',',':'),allow_nan=False)
                                          .replace('],[','],\n[')+'\n')
