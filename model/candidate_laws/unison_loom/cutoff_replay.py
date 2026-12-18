"""Check every signed path witness by reversing its launch sign in a copy."""
from collections import defaultdict
import json

import numpy as np

from ..unison.versions import hashes,THETA
from .cutoff_paths import archive,HERE,clock_fit


def targets(cases):
    calls = defaultdict(dict)
    for c in cases:
        for (i,w),hit,miss in c['checks']:
            for addr,shift in [(hit,0),(miss,1)]:
                if addr is not None:
                    j,t = addr
                    old = calls[i,w].setdefault(j,t+shift)
                    if old!=t+shift:
                        raise ValueError('different first imports')
    return calls


def change(i,w,sign,homes,chain):
    parents,bytes_,roots = chain
    here = roots[w].copy()
    data = bytes_[w-1,i:i+1].copy()
    if not sign or int(data[0,-1])!=sign%256:
        raise ValueError('wrong initial sign')
    data[0,-1] = (-sign)%256
    here[i] = hashes(roots[w-1][parents[i:i+1]],data)[0]
    affected = (here!=roots[w]).any(axis=1)
    first = np.zeros(len(here),int)
    if not affected[i]:
        raise ValueError('undetected sign')
    first[i] = w
    last = len(roots)-1
    for t in range(w+1,min(last,max(homes.values()))+1):
        use = affected[parents].any(axis=1)
        other = roots[t].copy()
        other[use] = hashes(here[parents[use]],bytes_[t-1,use])
        affected = (other!=roots[t]).any(axis=1)
        if (affected!=use).any():
            raise ValueError('lost an arrival')
        first[(first==0)&affected] = t
        here = other
    if any(first[j]!=(t if t<=last else 0) for j,t in homes.items()):
        raise ValueError('changed digest outside the stated timing')


def replay(key,cases):
    y,_,chain = archive(key)
    table = targets(cases)
    d = clock_fit.observations(key,json.loads((HERE/'manifest.json').read_bytes()),stop=52)
    probs = np.zeros(y.shape)
    probs[d['write']-1,d['end']] = clock_fit.plus(d,d['age']*THETA)
    seen = []
    for (i,w),dest in sorted(table.items()):
        p = probs[w-1,i]
        if not 0<p<1:
            raise ValueError('sign is fixed')
        sign = int(y[w-1,i])
        change(i,w,sign,dest,chain)
        seen.append([i,w,sign,round(float(p),10)])
    return dict(destinations=sum(map(len,table.values())),signs=seen)


if __name__=='__main__':
    data = json.loads((HERE/'cutoff_paths.json').read_bytes())
    out = {}
    for key,v in data.items():
        r = replay(key,v['signed'])
        print(key,len(r['signs']),r['destinations'],flush=True)
        out[key] = r
    (HERE/'cutoff_replay.json').write_text(json.dumps(out,separators=(',',':')).replace('],[','],\n[')+'\n')
