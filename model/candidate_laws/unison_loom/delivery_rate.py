"""One hand rate per emitter under the continuation of the same causal chart."""
import json
from math import exp,log,pi

import numpy as np

from . import clock_fit as cf, return_clock
from .remote_trips import HERE


def curve(d,theta):
    if not len(d):
        return np.zeros(cf.GRID+1)
    _,bounds = cf.curve(d,cf.GRID)
    return cf.score(d,theta)-np.maximum.accumulate(np.r_[bounds,bounds[0]])-1.e-8


def margin(m,maximum):
    k = min(cf.GRID,int(maximum/cf.DT+.5))
    return float(m[k])


def joint(rows):
    def score(ratio):
        return sum(margin(m,cap/ratio) for m,cap in rows)
    # If gamma = ratio * 2*pi*theta/log(3), increasing ratio narrows every allowed set.
    gain = score(1.)
    limit = None
    if gain>=log(20):
        lo,hi = 0.,1.
        for _ in range(40):
            q = (lo+hi)/2
            if score(q)>=log(20):
                hi = q
            else:
                lo = q
        limit = hi
    # Report a conservative floor for probabilities below the floating-point range.
    return dict(log_e=gain,tail=exp(-min(700.,max(0.,gain))),upper=limit)


def run():
    cases = json.loads((HERE/'final_bit.json').read_bytes())
    narrow = json.loads((HERE/'actuation.json').read_bytes())['examples']
    theta = json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    raw = {k:return_clock.read(k,theta)[0] for k in cases}
    result = {}
    for name in ['through_52','within','active_only']:
        signs = {}
        rows = []
        indices = []
        for key,group in cases.items():
            for r in group['cases']:
                home = r['source']
                gamma = r['limit']
                if name=='active_only':
                    if key not in narrow or home!=narrow[key]['source']:
                        continue
                    gamma = narrow[key]['bound']
                data = raw[key]
                keep = data['origin']==home
                if name=='within':
                    keep &= ((data['write']-data['age']>=r['s']+2)&(data['write']<=r['last']-1))
                d = data[keep]
                m = curve(d,theta)
                cap = gamma*log(3)/(2*pi)
                rows.append((m,cap))
                indices.append(key)
                signs[key+'-'+str(home)] = dict(count=len(d),threshold=cap,gamma=gamma,
                    gain=margin(m,cap),signs=[[int(x['write']),int(x['age']),int(x['end']),
                                bool(x['plus'])] for x in d])
        result[name] = dict(details=signs,n=sum(r['count'] for r in signs.values()),
            total=joint(rows),omissions={k:joint([r for j,r in zip(indices,rows,strict=True) if j!=k])
                                       for k in sorted(set(indices))})
    return result


if __name__=='__main__':
    out = run()
    (HERE/'delivery_rate.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for label,v in out.items():
        print(label,v['n'],v['total'],[round(y['log_e'],3) for y in v['omissions'].values()])
