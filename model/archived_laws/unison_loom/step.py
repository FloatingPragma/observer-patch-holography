"""Compare the field-step scale with an independent phase instrument."""
import json

import numpy as np
from scipy.linalg import solve
from scipy.stats import norm

from ..unison_dwell.read import receive
from . import balance, clock_fit
from .law import HERE, BOOKINGS
from .reader import S
from .score import WINDOW
from .surface import frame

RATIO = np.pi/2
ERROR = .05/3


def product(j,o,c,z,B,P=None):
    """Close at t selects directions. Predict the independent opening at t+1."""
    L = np.tri(len(c)-1)
    total = L@j[:-1]
    x = -(L@z[:-1])@B.T
    y = o[1:]-total
    w = c[:-1]-total
    if P is not None:
        w = (w@P)@P.T
    # A fixed time filter downweights accumulated noise. It sees only
    # the closings and transactions, no opening averages or loop readings.
    w = solve(np.eye(len(L))+.25*(L@L.T),w,assume_a='pos')
    a,b = np.sum(w*y),np.sum(w*x)
    v = np.sum(w*w)/S
    u = balance.ALPHA*np.sum((L.T@w@B)**2)/S
    return np.array([a,b,v,u])


def interval(row,alpha=ERROR):
    """Invert |a-h b| <= z sqrt(v+h²u) for an unrestricted real slope."""
    a,b,v,u = row
    z = norm.isf(alpha/2)
    den = b*b-z*z*u
    def check(h):
        return float((a-b*h)/np.sqrt(v+h*h*u))
    result = dict(estimate=float(a/b),z=[check(h) for h in [0,1/6,1/3,2/3]],
                  products=row.tolist(),interval=None)
    if den>0:
        half = z*np.sqrt(b*b*v+u*(a*a-v*z*z))
        result['interval'] = [float((a*b+s*half)/den) for s in [-1,1]]
    return result


def trial(key,manifest):
    info,tape,signs,receipts = receive(HERE/'records'/key)
    if receipts!=manifest[key]['receipts']:
        raise ValueError('wrong delivery')
    D,_,j,_,_,_,o,c,z,_ = balance.observations(info,tape,signs)
    C = balance.loops(info,D)
    B = C*(6/abs(C).sum(axis=0))
    P = frame(info)['P']
    rows = {}
    for name,t in [('forecast',WINDOW),('complete',len(o))]:
        for code,projection in [('raw',None),('low',P)]:
            rows[name+'_'+code] = product(j[:t],o[:t],c[:t],z[:t],B,projection)
    return rows


def compare(bounds,sign):
    if bounds is None or bounds[0]<=0:
        return None
    return [[a/(RATIO*bounds[1]),b/(RATIO*bounds[0])]
            for a,b in sign['outer_radians']]


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    old = json.loads((HERE/'clock_fit.json').read_bytes())
    keys = [f'L{l}-{s}' for l,s in BOOKINGS]
    raw = {k:trial(k,book) for k in keys}
    hands = {k:clock_fit.observations(k,book,independent=True) for k in keys}
    result = dict(omit=old['omit'],alpha_each=ERROR,phase_per_step=RATIO)
    ref = None
    for name in ['L1','L2','shorter']:
        chosen = [k for k in keys if k.startswith(name) or
                  (name=='shorter' and k[:2]=='L2' and k!=old['omit'])]
        fields = {code:interval(sum(raw[k][code] for k in chosen)) for code in raw[keys[0]]}
        sig = clock_fit.fit(np.concatenate([hands[k] for k in chosen]),ref,alpha=ERROR)
        if name=='L1':
            ref = sig['theta']
        ratios = {code:compare(f['interval'],sig) for code,f in fields.items()}
        result[name] = dict(fields=fields,signs=sig,ratios=ratios)
    return result


if __name__=='__main__':
    report = run()
    (HERE/'step.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
    for name in ['L1','L2','shorter']:
        r = report[name]
        print(name,r['signs']['count'],r['signs']['outer_radians'])
        for code,f in r['fields'].items():
            print(code,f['estimate'],f['interval'],np.round(f['z'],2),r['ratios'][code])
