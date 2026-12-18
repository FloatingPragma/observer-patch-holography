"""Signal power in paired electric increments and controls for their proposed drive."""
import json
from math import sqrt

import numpy as np
from scipy.linalg import solve
from scipy.stats import chi2, norm

from . import boundary, null_current, thermal
from .clock import HERE


def panel(d, cancel=False):
    y,v = null_current.pair(d)
    if cancel:
        y = .5*(d['close'][:-1]-d['opening'][1:])
        v = v[:-1]
    n = len(y)
    L = np.tri(n)
    D = np.eye(n)-np.eye(n,k=-1)
    j,g = d['j'][:n],d['loop'][:n]
    x = j-g
    V = (D*v)@D.T
    out = dict(n=y.size)
    for name,w in [('weighted',L.T@((L@x)/v[:,None])),('raw',x)]:
        out[name] = np.array([np.sum(w*(D@y)),np.sum(w*(V@w)),np.sum(w*w)])
    if not cancel:
        for name,driver,A in [('memory',x,L),('no_transfer',-g,L),
                              ('no_loop',j,L),('no_memory',x,np.eye(n))]:
            residual = y-A@driver
            out[name] = 0.
            for p in thermal.BANDS:
                z = residual[:,p]
                variance = d['alpha'][p][0]*d['k'][p][0]**2/3 if name!='no_loop' else 0.
                cov = np.diag(v)+variance*(A@A.T)
                out[name] += float(np.sum(z*solve(cov,z,assume_a='pos')))
    return out


def combine(rows):
    n = sum(d['n'] for d in rows)
    out = dict(n=n)
    for name in rows[0]:
        if name=='n':
            continue
        total = sum(d[name] for d in rows)
        if name in ('weighted','raw'):
            dot,variance,norm2 = total
            z = float(dot/sqrt(variance))
            lower = max(0.,float(dot-norm.isf(.025)*sqrt(variance)))**2/norm2
            out[name] = dict(projection=float(dot),variance=float(variance),norm2=float(norm2),
                             z=z,tail=float(norm.sf(z)),lower_power=float(lower))
        else:
            out[name] = dict(chi2=total, upper=float(chi2.sf(total,n)))
    return out


def report():
    keys = json.loads((HERE/'manifest.json').read_bytes())
    data = {k:boundary.read(k,v) for k,v in keys.items()}
    result = {}
    for name,cancel in [('signal',False),('cancel',True)]:
        panels = {k:panel(v,cancel) for k,v in data.items()}
        result[name] = {p or 'all':combine([v for k,v in panels.items() if k.startswith(p)])
                        for p in ['', 'L1', 'L2', *keys]}
    return result


if __name__ == '__main__':
    rows = report()
    (HERE/'incoming.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(rows['signal']['all'])
    print(rows['cancel']['all'])
    for key,d in rows['signal'].items():
        print(key, d['n'], round(d['weighted']['z'],3), round(d['weighted']['lower_power'],3))
