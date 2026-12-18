"""Can a common calibrated scalar explain the clock, cone and local drift?"""
import json

import numpy as np
from scipy.special import expit

from ..unison.round_screen import geometry, law as arc
from ..unison_dwell import read as common
from ..unison_dwell.boundary import observations
from .law import HERE, BOOKINGS
from .read import exposure
from .repeat import NEW


POWERS = {'optical':0.,'hand2':.5,'hand3':1.}


def forecast(rate,delta,noise,d,mean):
    """Predictable scalar tests. Every integrand uses the preceding rate only."""
    h,s = arc.H,arc.S
    out = {}
    z = np.log(d/mean[:,None])
    diff = d*np.expm1(z/2)
    weights = np.linalg.norm(diff[1:],axis=1)
    w = diff[1:]*rate[:-1]
    # Unit vectors are only needed if all rates vanish exactly or if all d coincide.
    lengths = np.linalg.norm(w,axis=1)
    w[lengths==0,0] = 1.
    weights[weights<1.e-12] = 0.
    w /= np.linalg.norm(w,axis=1)[:,None]
    v = 2*np.sum((w@noise)*w,axis=1)+s/2
    for name,b in POWERS.items():
        gain = d[1:]*np.exp(b*z[1:])
        error = delta[1:]-h*gain*rate[1:]
        var = v+h*h*np.sum((gain*w)**2,axis=1)/(2*s)
        pivot = np.sum(w*error,axis=1)/np.sqrt(var)
        out[name] = dict(numerator=float(weights@pivot),variance=float(weights@weights))
    return out


def trial(folder):
    info,tape,_,receipts = common.receive(folder)
    if (tape['lab'].size or tape['rate'][:,:,3].any() or
            (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('unexpected preparation')
    c = geometry.chart(info['faces'])
    G,m2 = common.matrices(c)
    _,C,xo,xc = observations(c,G,m2,tape)
    rate = tape['rate'][:,:,1]
    d = expit(-np.sqrt(1+np.arange(len(rate)))[:,None]*exposure(info,c)[:,:,0])
    mean = np.average(d,axis=1,weights=c.area)
    return dict(key=folder.name,writes=len(rate),sha256=receipts[0]['active_sha256'],
                forecasts=forecast(rate,xc-xo,C,d,mean))


def score(rows):
    def z(name,data):
        x = sum(t['forecasts'][name]['numerator'] for t in data)
        v = sum(t['forecasts'][name]['variance'] for t in data)
        return float(x/np.sqrt(v)) if v>0 else None
    longest = max(rows,key=lambda r:r['writes'])
    return dict(longest=longest['key'],increments=sum(max(0,t['writes']-1) for t in rows),
                all={k:z(k,rows) for k in POWERS},
                shorter={k:z(k,[t for t in rows if t is not longest]) for k in POWERS})


def run():
    results = {}
    for key,root,bookings in [('L1','records',BOOKINGS[:4]),('L2','records',BOOKINGS[4:]),
                              ('repeat','repeat',NEW)]:
        rows = [trial(HERE/root/f'L{l}-{seed}') for l,seed in bookings]
        results[key] = dict(trials=rows,summary=score(rows))
        print(key,results[key]['summary'],flush=True)
    return results


if __name__=='__main__':
    HERE.joinpath('metric.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
