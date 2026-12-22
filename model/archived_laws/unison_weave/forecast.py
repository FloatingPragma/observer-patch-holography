"""One-step comparisons from learned endpoint weights. No round chart or oscillator basis."""
import json
import numpy as np
from . import edges, field, pin
from .law import HERE, BOOKINGS
from ..unison_dwell import read


def features(info,tape,signs,X,a):
    """Every argument except y_t is available before the predicted rate."""
    ordinary, signed = field.reports(info,tape,signs)
    y = tape['rate'][:,:,1]
    prior = (tape['lo'][1:]+tape['hi'][1:])/2 @ X + a*tape['rate'][1:,:,0]
    return np.diff(y,axis=0)+prior, signed[1:]@X, ordinary[1:]@X


def run():
    rows = {}
    for level,seed in BOOKINGS:
        if level==2:
            name=f'L{level}-{seed}'
            rows[name]=read.receive(HERE/'records'/name)
    key = max(rows,key=lambda k:rows[k][0]['passes'])
    info,tape,signs,_ = rows[key]
    sides = edges.incidence(info['faces'])
    fit, _, _ = edges.estimate(edges.moments(tape,sides))
    X = np.zeros((len(sides),tape['rate'].shape[1]))
    X[np.arange(len(sides))[:,None],sides] = fit
    _,d,r,*_ = pin.statistics(tape)['drift']
    a = d/r
    u, v, _ = features(info,tape,signs,X,a)
    gamma = float(np.sum(u*v)/np.sum(v*v))
    report = {}
    for k,(info,tape,signs,receipts) in rows.items():
        if k==key:
            continue
        assert np.array_equal(sides,edges.incidence(info['faces']))
        u,v,w = features(info,tape,signs,X,a)
        costs = {label:float(np.sum((u-z)**2)) for label,z in
                 dict(signed=gamma*v, ordinary=gamma*w, reverse=-gamma*v, omit=0.).items()}
        report[k] = dict(count=u.size, squared=costs,sha=receipts[0]['active_sha256'])
    n = sum(x['count'] for x in report.values())
    return dict(training=key, a=a, gamma=gamma, count=n, scored=report,
                mse={k:sum(x['squared'][k] for x in report.values())/n for k in costs})


if __name__=='__main__':
    result=run()
    (HERE/'forecast.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result)
