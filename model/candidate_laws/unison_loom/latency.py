"""How much of a measured loop kick could arrive one active write late?"""
import json

import numpy as np
from scipy.linalg import solve, eigh

from ..unison_dwell.read import receive
from . import balance, reader
from .law import HERE, BOOKINGS


def packet(key):
    info,tape,signs,receipts = receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('different deliveries')
    _,_,j,_,_,_,o,c,z,B = balance.observations(info,tape,signs)
    return info,tape,signs,j,o,c,z,B/balance.H


def delayed(x):
    return np.concatenate((np.zeros_like(x[:1]),x[:-1]))


def products(j,o,c,z,B,guide=None):
    """Return two readings, their two predictors, and the covariance terms."""
    t = len(j)
    L = np.tri(t)
    raw = c-L@j if guide is None else -L@(guide@B.T)
    W = np.stack([raw,delayed(raw)])
    inverse = solve(np.eye(t)+.25*L@L.T, np.eye(t), assume_a='pos')
    W = inverse@W
    # The measured regressors use z, including its imprecision.
    M = (L.T@W)@B
    X = np.stack([M,np.zeros_like(M)])
    X[1,:,:-1] = M[:,1:]
    A = W.reshape(2,-1)
    F = X.reshape(2,2,-1)
    a = A@(o-L@j).ravel()
    m = -(F@z.ravel()).T
    V = A@A.T/balance.S
    Q = np.einsum('pik,qjk->pqij',F,F)*balance.ALPHA/balance.S
    return a,m,V,Q


def whiten(parts):
    a,m,V,Q = [np.sum(group,axis=0) for group in zip(*parts,strict=True)]
    T = np.linalg.inv(np.linalg.cholesky(V))
    return T@a,T@m,T@Q@T.T


def bound(parts,alpha=.05):
    a,m,Q = whiten(parts)
    # For y=(1-r,r), Q(y) <= rho I by convexity of squared norms.
    rho = max(np.linalg.eigvalsh(Q[k,k])[-1] for k in [0,1])
    c = -2*np.log(alpha)
    s = a@a-c
    # Necessary condition after eliminating any signed gain:
    # y' [m'aa'm - s(m'm - c*rho*11')] y >= 0.
    D = np.outer(m.T@a,m.T@a)-s*(m.T@m-c*rho)
    delta = np.array([-1.,1.])
    coeff = np.array([delta@D@delta,2*D[0]@delta,D[0,0]])
    cuts = [0.,1.]+[x.real for x in np.roots(coeff) if abs(x.imag)<1e-8 and 0<x.real<1]
    valid = [v for v in cuts if np.polyval(coeff,v)>=-1e-8*max(1.,max(abs(coeff)))]
    controls = {}
    for r in [0.,.5,1.]:
        y = np.array([1-r,r])
        q = np.einsum('p,q,pqij->ij',y,y,Q)
        u = m@y
        def score(g):
            x = a-g*u
            return x@np.linalg.solve(np.eye(2)+g*g*q,x)
        # Exact profiled statistic in the eigenbasis of q.
        from numpy.polynomial import Polynomial
        d,R = eigh(q)
        v,w = R.T@a,R.T@u
        f,g = [Polynomial([x,-z]) for x,z in zip(v,w,strict=True)]
        h,k = [Polynomial([1.,0.,x]) for x in d]
        num,den = f*f*k+g*g*h,h*k
        roots = (num.deriv()*den-den.deriv()*num).roots()
        best = min([score(x.real) for x in roots if abs(x.imag)<1.e-7]+
                   [score(0.),float((w*w/d).sum())])
        controls[str(r)] = dict(profile=best,tail_bound=np.exp(-best/2),
                                at_declared=score(balance.H))
    return dict(outer=[min(valid),max(valid)] if valid else [],
                zero_gain=a@a,unrestricted=np.linalg.solve(m,a).tolist(),
                rho=rho,coeff=coeff.tolist(),controls=controls)


def trial(key):
    info,tape,signs,j,o,c,z,B = packet(key)
    t = min(len(j)-1,24)
    contrast = (tape['lo']-tape['hi'])/2
    pred = reader.replay(info,dict(lo=contrast,hi=-contrast),signs,stop=t)['loop']
    guide = (2*pred[:,:,1]-3*pred[:,:,3])/5
    def stats(t,reference=None):
        return products(j[:t],o[1:t+1],c[:t],z[:t],B,reference)
    return dict(raw=stats(t),weighted=stats(t,guide),full=stats(len(j)-1))


def run():
    rows = {f'L{l}-{s}':trial(f'L{l}-{s}') for l,s in BOOKINGS}
    result = {}
    for name in ['L1','L2','shorter']:
        subset = [r for key,r in rows.items() if key.startswith(name)
                  or (name=='shorter' and key.startswith('L2') and key!='L2-6093')]
        result[name] = {k:bound([r[k] for r in subset]) for k in subset[0]}
    return result


if __name__=='__main__':
    report = run()
    (HERE/'latency.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    for name,rows in report.items():
        for k,x in rows.items():
            print(name,k,x['outer'],x['unrestricted'],
                  [v['tail_bound'] for v in x['controls'].values()])
