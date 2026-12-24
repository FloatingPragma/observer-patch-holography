"""Finite-band quantum reading and independent-probe control for Loom."""
import json

import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.stats import chi2

from .law import HERE, BOOKINGS
from .surface import read, H, S


def quiet(k):
    """Covariance of (X,P) per unit action in reported central units."""
    freq = k*np.sqrt(1-(H*k/2)**2)
    return 3/freq*np.array([[1.,H*k*k/2],[H*k*k/2,k*k]])


def response(t,k,alpha):
    """Whitened maps from initial fluctuations and successive probe kicks."""
    # Source shifts only the means. Each step probes P, kX + magnetization, P'.
    nq = 3*t
    x = np.zeros(nq+2)
    p = np.zeros_like(x)
    x[:2],p[:2] = np.linalg.cholesky(quiet(k))
    a,b = np.sqrt(S),np.sqrt(S/alpha)
    rows = np.zeros((nq,nq+2))
    for i in range(0,nq,3):
        rows[i] = a*p
        x[i+2] += 3*a
        rows[i+1] = b*k*x
        p[i+3] -= 3*k*b
        p -= H*k*k*x
        rows[i+2] = a*p
        x[i+4] += 3*a
        x += H*p
    return rows[:,:2],rows[:,2:]


def budget(t,k,alpha):
    """Frobenius norms bound both the KL loss and the largest eigenvalue."""
    u,v = response(t,k,alpha)
    # Tr(A²), Tr(AB), Tr(B²), where A=uu' and B=vv'.
    return np.array([np.sum((u.T@u)**2),np.sum((u.T@v)**2),np.sum((v.T@v)**2)])


def norm2(traces, kappa, probe=1.):
    a,b,c = traces
    return kappa**2*(a+2*kappa*b/probe+kappa**2*c/probe**2)


def impulse(t,k,alpha):
    """Remove arbitrary classical magnetic drives from every measurement."""
    L = np.tri(t)
    U = np.vstack([L-np.eye(t),L])
    V = (np.eye(2*t)+alpha*(H*k)**2*U@U.T)/S
    return U,V


def constant_test(d, band):
    """One fixed GLS contrast per mode. Excludes no uncertain drive by fitting."""
    t = len(d['y'])
    k,alpha = d['k'][band][0],d['alpha'][band][0]
    U,V = impulse(t,k,alpha)
    residual = np.vstack([d['o'][:,band],d['y'][:,band]])-U@(
        d['j'][:,band]-H*k*d['g'][:,band])
    w = solve(V,np.ones(2*t),assume_a="pos")
    w /= w.sum()
    v0 = float(w@V@w)
    v1 = float(quiet(k)[1,1])
    v2 = float(9*k*k*S/alpha*np.sum((w@U)**2))
    return dict(dof=residual.shape[1],measured=float(np.sum((w@residual)**2)),
                v0=v0,v1=v1,v2=v2)


def fit(rows):
    n = sum(r['dof'] for r in rows)
    threshold = chi2.ppf(.05,n)
    def score(x):
        return sum(r['measured']/(r['v0']+x*r['v1']+x*x*r['v2']) for r in rows)
    hi = 1.
    while score(hi)>threshold:
        hi *= 2
    limit = brentq(lambda x:score(x)-threshold,0,hi) if score(0)>threshold else 0.
    return dict(n=n,zero=score(0),unit=score(1.),threshold=threshold,upper95=limit,
                lower_tail_zero=float(chi2.cdf(score(0),n)),
                lower_tail_unit=float(chi2.cdf(score(1),n)))

def run():
    data = {f'L{l}-{s}':read(f'L{l}-{s}') for l,s in BOOKINGS}
    longest = max(data,key=lambda key:len(data[key]['y']))
    scores,blocks = {},{}
    total = np.zeros(3)
    for key,d in data.items():
        scores[key],blocks[key] = [],[]
        for band in (slice(3),slice(3,8)):
            row = constant_test(d,band)
            scores[key].append(row)
            t = len(d['y'])
            k,alpha = d['k'][band][0],d['alpha'][band][0]
            part = budget(t,k,alpha)
            total += row['dof']*part
            blocks[key].append(part.tolist())
    def approx(x):
        return float(np.sqrt(norm2(total,x)/8))
    def exact(x):
        return float(np.sqrt(max(norm2(b,x,.5) for pair in blocks.values() for b in pair)))
    limits = {}
    for name,fun,bound in [('independent',approx,.05),('correlated',exact,.5)]:
        root = brentq(lambda x:fun(x)-bound,0.,1.)
        safe = float(np.floor(root*1e6)*1e-6)
        limits[name] = dict(kappa=safe,bound=fun(safe))
    panels = {}
    for name,level in [('all',''),('L1','L1'),('L2','L2'),('shorter','L2')]:
        rows = [r for key,pair in scores.items() if key.startswith(level)
                and (name!='shorter' or key!=longest) for r in pair]
        panels[name] = fit(rows)
    return dict(omit=longest,measurements=24*sum(len(d['y']) for d in data.values()),
                panels=panels,limits=limits,scores=scores,blocks=blocks,total=total.tolist())


if __name__=='__main__':
    report = run()
    (HERE/'quantum_surface.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
    print(report['panels'],report['limits'])
