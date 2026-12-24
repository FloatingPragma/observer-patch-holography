"""How many distinct station pairs must violate a trial minimum range?"""
from collections import defaultdict
import json
import numpy as np

from . import exchange_meter as em
from .travel import HERE,KEYS


def addresses(d,part):
    order = np.argmax(np.stack([part[k] for k in KEYS]),axis=0)
    visits = defaultdict(list)
    for j,(key,i,k) in enumerate(zip(order,d['origin'][:,0],d['end'][:,0],strict=True)):
        visits[int(key),int(i),int(k)].append(j)
    return list(visits.values())


def costs(d,theta,r):
    a,z,on,off = em.instruments(d,theta,r)
    M = em.maximum(a,z,on,off,theta,r)
    M0 = em.maximum(a,z,on,off,theta,0.)
    score = em.betting(d,theta,r)
    return score[:,1],score[:,0]*np.maximum(0.,np.log(M0)-np.log(M))


def lower(target,charges):
    if target<=0:
        return 0
    return int(np.searchsorted(np.cumsum(np.sort(charges)[::-1]),target,side='left')+1)


def analyze(values,charges,visits):
    cols = [sum(charges[u]) for u in visits]
    score = float(sum(values))
    gap = score+np.log(em.ALPHA)-1.e-6
    first = [u[0] for u in visits if len(u)>1]
    last = [u[-1] for u in visits if len(u)>1]
    return dict(exchanges=lower(gap,charges),addresses=lower(gap,cols),
                cost=float(sum(cols)),first=float(sum(values[first])),
                last=float(sum(values[last])),second_needed=lower(gap-sum(
                    max(charges[u]) for u in visits),[sum(charges[u])-max(charges[u]) for u in visits]))


def run():
    d,part = em.paired()
    visits = addresses(d,part)
    out = dict(pairs=len(visits),repetitions=np.bincount([len(u) for u in visits]).tolist(),
               tests={})
    for tag,theta in em.ANGLE.items():
        trials = {}
        for r in em.DISTANCES:
            values,c = costs(d,theta,r)
            trials[str(r)] = analyze(values,c,visits)
        out['tests'][tag] = trials
        print(tag,trials)
    return out


if __name__=='__main__':
    (HERE/'exchange_count.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
