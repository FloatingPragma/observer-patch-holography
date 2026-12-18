"""Score revealed and folded detector readings and the separate source meter."""
import json
import numpy as np
from scipy.special import erf
from scipy.stats import chi2

from . import polarity as p
from .phase_records import HERE

LABELS = ['all','first24','later','shorter','home','small']


def select(name,d,a):
    if name=='first24':
        return np.full(a.n.shape,a.label<24,bool)
    if name=='later':
        return np.full(a.n.shape,a.label>=24,bool)
    if name=='shorter':
        return np.full(a.n.shape,d.key.split('-')[1][0]!='6',bool)
    if name=='home':
        return np.isin(a.corner,d.local)
    if name=='small':
        return abs(a.height)<.25
    return np.ones(a.n.shape,bool)


def source(d,entries,label,projection):
    """Retain all cross terms between repeated electric and loop readings."""
    B = p.packet(d.key)[-1]
    weights = np.zeros((p.END,len(B)))
    signal,power = 0.,0.
    for a in entries:
        active = select(label,d,a)
        if projection=='circulation':
            v = a.sign*a.n*active
            weights[a.label-1] = d.C[:,a.corner]@v
            signal += a.electric@v
            power += v@v
        else:
            v = a.sign*active
            weights[a.label-1] = v@a.delta
            signal += a.branch@v
            power += np.sum(a.delta[active]**2)
    if np.any(weights[[0,-1]]):
        raise ValueError('end effects')
    # Each averaged electric pair has variance 3/2. Each force
    # channel has variance 39/25, independent of all those pairs.
    var = 6*np.sum(np.diff(weights,axis=0)**2)+4*(39/25)/9*np.sum((weights@B)**2)
    return np.array([signal,power,var])


def estimate(row):
    a,b,v = row
    if b<=0:
        return None
    return dict(gain=a/b,se=np.sqrt(v)/b,power=b,noise=v)


def logcosh(x):
    return np.logaddexp(x,-x)-np.log(2.)


def direction(z,y):
    d2 = z@z
    if not d2:
        return None
    return dict(gain=(z@y)/d2,se=1/np.sqrt(d2),nats=z@y-d2/2,
                upper=float(chi2.sf((z-y)@(z-y),len(z))))


def score(data):
    n,x,h,a,b,before,blank,cost = np.array(data).T
    # All three stated normal errors have unit variance after scaling.
    a,b,before,blank = np.array([a,b,before,blank])/np.sqrt(3)
    c = 2*x*np.sin(n/12)/np.sqrt(3)
    z = c*h
    even = 2*np.cos(n/12)*h/np.sqrt(3)
    gate = abs(b)<abs(blank)
    shift = erf(z/2)**2/2
    fold = logcosh(z*b)-z*z/2
    gate_gain = np.log1p(np.where(gate,-2*shift,2*shift))
    out = dict(eligible=len(z),nonzero=int((n!=0).sum()),cost_nonzero=int((cost>0).sum()),
               no_circulation=int(((cost>0)&(n==0)).sum()),even=direction(even,a),
               odd=direction(z,b),before=direction(z,before),blank=direction(z,blank),
               folded_nats=float(fold.sum()),gate_nats=float(gate_gain.sum()),
               gates=int(gate.sum()),expected=len(z)/2-shift.sum(),
               gate_sd=np.sqrt(len(z)/4-shift@shift),gate_distance=2*np.linalg.norm(shift))
    if c@c>0:
        # Best constant height with the amplitude direction projected out.
        v = z-c*((c@z)/(c@c))
        out.update(height=direction(v,b),constant=(c@b)/(c@c),
                   over_constant=out['odd']['nats']-(c@b)**2/(2*(c@c)),
                   gate_z=(shift@(.5-gate))/np.linalg.norm(shift))
    return out


def collect(d,kind):
    items = list(p.survey(d,kind))
    out = {}
    for label in LABELS:
        values = []
        for a in items:
            k = select(label,d,a)
            values.extend(np.column_stack((a.n,a.sign,a.height,a.even,a.odd,a.prior,
                                           a.reference,np.sum(a.delta*a.delta,axis=1)))[k])
        src = {mode:source(d,items,label,mode) for mode in ['circulation','transfer']}
        out[label] = (values,src)
    return out


def report(records):
    result = {}
    for label in LABELS:
        rows = [v[label] for v in records.values()]
        combined = [r for a,_ in rows for r in a]
        if combined:
            entry = score(combined)
            entry['source'] = {k:estimate(sum(r[k] for _,r in rows)) for k in rows[0][1]}
            result[label] = entry
    result['individual'] = {k:score(v['all'][0]) for k,v in records.items()}
    return result


def run():
    out = {}
    for l in [1,2]:
        series = p.group(l)
        for kind in ['ring','single']:
            data = {d.key:collect(d,kind) for d in series}
            result = report(data)
            out[f'L{l}-{kind}'] = result
            r = result['all']
            print(l,kind,r['eligible'],r['odd'],r['source']['circulation'],flush=True)
    return out


if __name__=='__main__':
    (HERE/'polarity_scores.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
