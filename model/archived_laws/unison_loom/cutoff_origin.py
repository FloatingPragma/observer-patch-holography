"""Direct modular conversion using just opposite misses, self storage and parent imports."""
import json
from math import log, pi
import numpy as np

from . import cutoff_clock as cc
from .cutoff_paths import HERE, KEYS, archive, return_clock


def windows(key,opposite,stop):
    y,D,chain = archive(key)
    # Use the worst return lag on this graph for every origin.
    T = len(y)
    k = T-2*int(D.max())
    last = min(k,stop)
    if last<=2:
        return [],0
    n = last//2
    rows = []
    for i,u in enumerate(opposite):
        j = int(chain[0][i,1])
        v = int(opposite[j])
        if D[u,v]!=1 or 2+2*n>len(y) or (k+2*D[i,v]>T):
            raise ValueError('bad window')
        rows.append(dict(origin=i,relay=v,start=2,through=last,later=k))
    return rows,n


def run():
    opposite = np.array(json.loads((HERE/'cutoff_dimension.json').read_bytes())['certificate']['opposite'])
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    out = {}
    for key in KEYS:
        data = return_clock.read(key,theta)[0]
        result = {}
        for stop in [24,return_clock.STOP]:
            rows,n = windows(key,opposite,stop)
            if not n:
                continue
            sample = cc.select(data,rows)
            rho = 1-2/(1+n)
            scores = {k:cc.scores({key:v},theta,rho) for k,v in
                      [('all',sample),('zero',sample[sample['origin']==0]),
                       ('unmoved',sample[sample['stay']])]}
            cap = log(3)*log(1+n)/(2*pi)
            if abs(cap-scores['all']['allowance'])>1.e-12:
                raise ValueError('wrong limit')
            result[str(stop)] = dict(through=rows[0]['through'],later=rows[0]['later'],
                   steps=n,allowance=cap,scores=scores,readings=cc.readings(sample))
            print(key,stop,rows[0]['through'],n,round(cap,4),
                  [[s['n'],round(s['separate'],2),round(s['lower'],2)] for s in scores.values()],flush=True)
        out[key] = result
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_origin.json').write_text(json.dumps(doc,separators=(',',':')).replace('],[','],\n[')+'\n')
