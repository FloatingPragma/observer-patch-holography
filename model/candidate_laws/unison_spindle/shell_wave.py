"""Does a transparent spherical shell radiate the measured electric signal?"""
import json
from math import ceil

import numpy as np
from scipy.linalg import cholesky, solve_triangular, toeplitz
from scipy.stats import chi2

from . import boundary, thermal
from .clock import HERE


def traces(level, degree, K, delay=0.):
    """After each impulse take a right limit at zero, a left limit at diameter."""
    if degree not in (1,2) or not 0 <= delay <= 1 or K < 0:
        raise ValueError('outside the tested shell model')
    a = boundary.geometry(level, 0.)[0]
    b = boundary.geometry(level, K)[0]
    d = np.arange(ceil(2*a)) + delay
    keep = d <= 2*b
    t = d[keep]
    if K:
        y = np.sinh(K*t/2)/(K*a)
    else:
        y = t/(2*a)
    x = 1-2*y*y
    out = np.zeros_like(d)
    out[keep] = x if degree==1 else (3*x*x-1)/2
    return out


def sweep(size, taps):
    return toeplitz(np.pad(taps,(0,max(0,size-len(taps))))[:size],
                    np.r_[taps[0],np.zeros(size-1)])


def sample(v, degree, taps, readout='closing', first=None):
    size = len(v['close'])
    part = thermal.BANDS[degree-1]
    # Always keep the same rows at every curvature and timing.
    start = ceil(2*boundary.geometry(v['level'],0.)[0]) if first is None else first
    if size-1 <= start:
        return None
    H = sweep(size,taps)[start:-1]
    c = v['close'][start:-1,part]
    o = v['opening'][start+1:,part]
    observed = dict(closing=c, next_opening=o, mean=.5*(c+o))[readout]
    predicted = H@(v['j'][:,part]-v['loop'][:,part])
    noise = 1.5 if readout=='mean' else 3.
    k = v['k'][part][0]
    alpha = v['alpha'][part][0]
    variance = 3*alpha*(k/3)**2
    cov = noise*np.eye(len(H))+variance*(H@H.T)
    z = solve_triangular(cholesky(cov, lower=True), observed-predicted, lower=True)
    return dict(first_close=start+1, last_close=size-1, n=z.size, chi2=float(np.sum(z*z)),
                rms=float(np.sqrt(np.mean((observed-predicted)**2))))


def compare(data, level, degree, model, readout='closing', first=None):
    take = {}
    for key, v in data.items():
        if v['level']==level:
            d = sample(v,degree,model(v),readout,first)
            if d is not None:
                take[key] = d
    n = sum(d['n'] for d in take.values())
    val = sum(d['chi2'] for d in take.values())
    return dict(panel=take, n=n, chi2=val, upper=float(chi2.sf(val,n)))


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    data = {k:boundary.read(k,v) for k,v in manifest.items()}
    result = {}
    for level in [1,2]:
        for degree in [1,2]:
            out = result[f'L{level}_l{degree}'] = {}
            for name,K in boundary.CURVATURE.items():
                for readout,delay in [('closing',0.), ('half',.5), ('next_opening',1.)]:
                    values = traces(level,degree,K,delay)
                    out[name+'_'+readout] = dict(taps=values.tolist(),**compare(
                        data,level,degree,lambda v:values,
                        'closing' if readout=='half' else readout))
            for readout in ['closing','next_opening','mean']:
                n = ceil(2*boundary.geometry(level,0.)[0])
                out['short_'+readout] = compare(data,level,degree,lambda v:np.ones(n),readout)
                out['memory_'+readout] = compare(data,level,degree,
                                                  lambda v:np.ones(len(v['close'])),readout)
    return result


if __name__ == '__main__':
    rows = report()
    (HERE/'shell_wave.json').write_text(json.dumps(rows, indent=2, allow_nan=False)+'\n')
    for group, items in rows.items():
        print(group, items['hand_closing']['n'])
        for k,r in items.items():
            if 'slow' not in k:
                print(k, round(r['chi2']/r['n'],3), '%.3g'%r['upper'])
