"""Compare the time allowed by a later return to actual, non-overlapping hand signs."""
import json
from math import log,pi

import numpy as np

from .cutoff_paths import HERE,KEYS,return_clock,clock_fit
from .rim_range import phase_cells,allocate


def select(data,paths):
    mask = np.zeros(len(data),bool)
    used = set()
    for row in paths:
        a = row['origin']
        if a in used or row['later']<row['through']:
            raise ValueError('reused origin or overlapping flight and launch')
        used.add(a)
        mask |= ((data['origin']==a)&(data['write']-data['age']>=row['start'])
                 &(data['write']<=row['through']))
    ans = data[mask]
    for origin in np.unique(ans['origin']):
        d = ans[ans['origin']==origin]
        if np.any(d['write'][:-1]>d['write'][1:]-d['age'][1:]):
            raise ValueError('clock intervals overlap')
    return ans


def phase_limit(rho):
    if not 0<=rho<1:
        raise ValueError('require a fraction below one')
    return log(3)*log(2/(1-rho))/(2*pi)


def scores(parts,theta,rho=0.,mirror=True,n=128,slack=1.e-7):
    allowed = phase_limit(rho)
    per = {}
    exceptions = []
    for key,d in parts.items():
        weights = phase_cells(d,allowed,mirror,n)
        weights = np.log(np.minimum(1.,np.exp(weights)+slack))
        unrestricted = np.where(d['plus'],d['offset'],1-d['offset'])+abs(d['cross'])
        free = np.log(np.minimum(1.,unrestricted+slack+1.e-13))
        ref = clock_fit.score(d,theta)
        bound = 0.
        for a in np.unique(d['origin']):
            m = d['origin']==a
            mat = weights[m]
            cap = float(mat.max()) if len(mat)==1 else allocate(mat)
            bound += cap
            exceptions.append(max(0.,float(free[m].sum())-cap))
        per[key] = dict(n=len(d),origins=len(np.unique(d['origin'])),reference=ref,
                        single=float(ref-weights.max(axis=1).sum()),pooled=ref-bound)
    loss = sum(x['pooled'] for x in per.values())-1.e-7
    worst = loss-np.cumsum([0.,*sorted(exceptions,reverse=True)])
    end = int(np.count_nonzero(worst>log(20)))
    return dict(allowance=allowed,n=sum(x['n'] for x in per.values()),histories=len(exceptions),
                separate=sum(x['single'] for x in per.values())-1.e-7,lower=loss,by_key=per,
                min_exceptions=end,prior=float(worst[end-1]) if end else None,
                at_bound=float(worst[end]) if end<len(worst) else None)


def readings(d):
    return [[int(r[k]) for k in ('origin','write','age','end','plus','stay')]+
            [float(v) for v in (r['offset'],r['cross'].real,r['cross'].imag)] for r in d]


def run():
    windows = json.loads((HERE/'cutoff_paths.json').read_bytes())
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    data = {key:return_clock.read(key,theta) for key in KEYS}
    doc = dict(theta=theta,errors={key:x[1] for key,x in data.items()})
    for mode in ['signed','all_packets']:
        q = {k:select(d[0],windows[k][mode]) for k,d in data.items()}
        subsets = dict(zero={k:d[d['origin']==0] for k,d in q.items()},
                       unmoved={k:d[d['stay']] for k,d in q.items()},
                       prefix={k:d[d['write']<=24] for k,d in q.items()},
                       omit={k:d for k,d in q.items() if k!=KEYS[0]})
        stats = {k:scores(part,theta) for k,part in subsets.items()}
        stats.update(oriented=scores(q,theta,mirror=False),relaxed=scores(q,theta,slack=.01))
        scan = {str(rho):scores(q,theta,rho) for rho in [0.,.5,.9,.95,.99]}
        doc[mode] = dict(rows={k:readings(d) for k,d in q.items()},controls=stats,scan=scan)
        for k,v in {**stats,**scan}.items():
            print(mode,k,v['n'],v['histories'],round(v['separate'],3),round(v['lower'],3),
                  v['min_exceptions'],flush=True)
    return doc


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_clock.json').write_text(json.dumps(doc,separators=(',',':'),allow_nan=False)
                                          .replace('],[','],\n[')+'\n')
