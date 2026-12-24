"""Can observers distinguish partial gain times without predicting link matrices?"""
import json
import numpy as np

from . import phase_step as ph, travel_chart as chart
from .phase_records import group, HERE


def sites(d):
    p = np.array(json.loads((HERE/'travel_chart.json').read_bytes())[d.key]['sites'],dtype=np.int64)
    chart.certify(d,p)
    return p


def slots(p,q):
    x = p[320:,3]/chart.U
    t = x if q==1. else np.log1p((q-1)*x)/np.log(q)
    return t[:480],t[480:]


def delayed(d,q):
    slot,_ = slots(sites(d),q)
    X = (d.gains[:-1]*slot)@d.C
    y = d.doublet[1:]*d.doublet[:-1].conj()
    return y*np.exp(1j*(d.close[:-1]+d.opening[1:])/12)*X,-X/6


def panels(series,q,count=1200):
    parity = np.concatenate([np.arange(len(d.stock)-1)%2 for d in series])
    data = [delayed(d,q) for d in series]
    result = {}
    for local in [False,True]:
        z,x = (np.vstack([m[:,d.local] if local else m for m,d in zip(col,series,strict=True)])
               for col in zip(*data,strict=True))
        v,e = ph.cells(z,x,0.,1.,count)
        for key in (['home'] if local else ['all','through24','after24','omit_longest']):
            take = ph.masks(series,key)
            idx = [take & (parity==k) for k in (0,1)]
            cs = [(i,z,x) for i in idx]
            gs = [(i,v,e) for i in idx]
            result[key] = dict(used=int(np.count_nonzero(x[take])),
                               pairs=int(take.sum()*x.shape[1]),
                               trials={str(a):ph.exact(cs,a) for a in [0.,.5,1.]},
                               outer=ph.regions(gs,0.,1.,count,.05),
                               family=ph.regions(gs,0.,1.,count,.05/15))
    return result


def run():
    series = group(2)
    if series[0].key!='L2-6093':
        raise ValueError('omission mismatch')
    return {str(q):panels(series,q) for q in [1.,.999,1.001]}


if __name__=='__main__':
    results = run()
    (HERE/'impulse_phase.json').write_text(json.dumps(results,allow_nan=False,indent=2)+'\n')
    for key,v in results['1.0'].items():
        print(key,v['used'],v['outer'],v['family'],[x['tail'] for x in v['trials'].values()])
