"""Can the other electric report act as a calibrated outgoing horizon meter?"""
import json

import numpy as np
from scipy.linalg import solve
from scipy.special import hyp1f1
from scipy.stats import chi2, norm

from . import boundary, thermal
from .clock import HERE


def response(length, degree, rate, smooth=True):
    """Equal optical origins and antipodal map with the flat reflection sign."""
    if rate<0 or degree not in (1,2):
        raise ValueError('unregistered horizon')
    u = np.arange(1,length)
    lag = np.arange(length)-u[:,None]
    if not rate:
        return -(lag>=0).astype(float),np.ones((len(u),1))
    r = np.exp(-rate*np.maximum(lag,0))
    a = 3 if smooth else 1
    def term(m):
        # Unit interval moment of exp(-m K s) against the Beta(a,a) profile.
        return r**m*hyp1f1(a,2*a,-m*rate)
    taps = 1-2*term(1) if degree==1 else -(1-6*term(1)+6*term(2))
    # An arbitrary future changes only degree+1 moments. Work on a bounded
    # scale even when exp(K*length) itself overflows.
    x = np.expm1(rate*(u-u[-1]))/np.expm1(rate*(u[0]-u[-1]))
    return np.where(lag>=0,taps,0.),x[:,None]**np.arange(degree+1)


def trial(d, degree, rate, reverse=False, smooth=True):
    p = thermal.BANDS[degree-1]
    H,F = response(len(d['j']),degree,rate,smooth)
    if np.linalg.matrix_rank(F)!=F.shape[1]:
        raise ArithmeticError('degenerate future span')
    Q = np.linalg.qr(F,mode='complete')[0][:,F.shape[1]:]
    y = d['close'][:-1,p] if reverse else d['opening'][1:,p]
    h = Q.T@H
    z = Q.T@y-h@(d['j']-d['loop'])[:,p]
    V = 3*np.eye(len(h))+d['alpha'][p][0]*d['k'][p][0]**2/3*(h@h.T)
    return dict(n=z.size, chi2=float(np.sum(z*solve(V,z,assume_a='pos'))))


def pairs(d):
    """Choose disjoint intervals with a separate instrument, before reading P."""
    n = (len(d['j'])-1)//2
    if n<4:
        return None
    predicted = np.cumsum(d['j']-d['loop'],axis=0)[:2*n,:3]
    order = np.argsort(predicted.reshape(n,2,3).mean(1),axis=0)
    count = n//4
    lo,hi = order[:count], order[-count:]
    c,o = d['close'][:2*n,:3],d['opening'][1:2*n+1,:3]
    def contrast(y):
        w = y.reshape(n,2,3)
        low = np.take_along_axis(w.max(1),lo,axis=0)
        high = np.take_along_axis(w.min(1),hi,axis=0)
        return float((high-low).sum())
    return dict(n=3*count,signal=contrast(.5*(c+o)),cancel=contrast(.5*(c-o)),
                high=hi.tolist(),low=lo.tolist())


def bracket(data):
    rows = {k:d for k,v in data.items() if (d:=pairs(v)) is not None}
    out = dict(panels=rows)
    for p in ('','L1','L2'):
        r = [d for k,d in rows.items() if k.startswith(p)]
        n = sum(d['n'] for d in r)
        summary = out[p or 'all'] = dict(n=n)
        for name in ('signal','cancel'):
            total = sum(d[name] for d in r)
            z = float(total/np.sqrt(3*n))
            summary[name] = dict(sum=total,z=z,upper=float(norm.sf(z)))
    return out


def midpoint(d,reverse=False):
    c,o = d['close'][:-1,:3],d['opening'][1:,:3]
    if reverse:
        c,o = o,c
    w = .5*(o[1:]+o[:-1])
    w -= w.mean(axis=0)
    W = .5*(np.vstack([np.zeros(3),w])+np.vstack([w,np.zeros(3)]))
    x = (d['j']-d['loop'])[1:-1,:3]
    s2 = d['alpha'][0]*d['k'][0]**2/3
    return dict(n=w.size,projection=float(np.sum(W*c)),penalty=float(.5*np.sum(abs(w*x))),
                variance=float(3*np.sum(W*W)+.25*s2*np.sum(w*w)))


def midpoint_test(data,reverse=False):
    rows = {k:midpoint(d,reverse) for k,d in data.items()}
    out = dict(panels=rows)
    for p in ('','L1','L2',*rows):
        r = [d for k,d in rows.items() if k.startswith(p)]
        totals = {k:sum(d[k] for d in r) for k in r[0]}
        z = float((totals['projection']-totals['penalty'])/np.sqrt(totals['variance']))
        out[p or 'all'] = dict(**totals,z=z,upper=float(norm.sf(z)))
    return out


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    data = {k:boundary.read(k,v) for k,v in manifest.items()}
    results = {}
    for model,rate in boundary.CURVATURE.items():
        for kind,kw in [('opening',{}),('closing',dict(reverse=True)),('box',dict(smooth=False))]:
            rows = {k:[trial(d,l,rate,**kw) for l in [1,2]] for k,d in data.items()}
            summary = {}
            for name,labels in [('dipole',[0]),('quadrupole',[1]),('all',[0,1])]:
                n = sum(run[l]['n'] for run in rows.values() for l in labels)
                val = sum(run[l]['chi2'] for run in rows.values() for l in labels)
                summary[name] = dict(n=n,chi2=val,upper=float(chi2.sf(val,n)))
            results[model+'_'+kind] = dict(**summary,panels=rows)
    results['bracket'] = bracket(data)
    results['midpoint'] = midpoint_test(data)
    results['reverse'] = midpoint_test(data,True)
    return results


if __name__ == '__main__':
    out = report()
    (HERE/'outgoing.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for key,row in out.items():
        if key in ('bracket','midpoint','reverse'):
            print(row['all'],row['L1'],row['L2'])
            continue
        print(key, row['all'], *(float('%.4g'%row[k]['upper']) for k in ['dipole','quadrupole']))
