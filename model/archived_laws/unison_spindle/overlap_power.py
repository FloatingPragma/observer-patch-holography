"""Independent tests of the distinguishability of two electric reports."""
import json
from math import log, sqrt

import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.stats import chi2, ncx2

from ..unison_loom import balance, maxwell_sky, surface
from . import spacing
from .clock import HERE


def angles(info,D):
    unit = maxwell_sky.unit
    xyz = surface.chart(info['faces']).xyz
    homes = unit(xyz[np.array(info['faces'])].sum(axis=1))
    return unit(abs(D).T@homes)


def receive(key, row):
    info,tape,signs,receipts = spacing.receive(HERE/'records'/key)
    if receipts!=row['receipts']:
        raise ValueError('unmatched deliveries')
    D,_,J,_,delta,_,o,c,z,B = balance.observations(info,tape,signs)
    X = J-z@B.T
    if not np.allclose(X@D.T,delta,atol=1.e-10,rtol=0.):
        raise ArithmeticError('nonzero loop divergence')
    return dict(D=D,J=J,X=X,Y=c-o,U=3*balance.ALPHA*B@B.T,delta=delta,n=angles(info,D),
                peers=np.asarray(info['partners']),cancel=c[:-1]-o[1:])


def potential(data):
    D,delta = data['D'],data['delta']
    A = D[:-1]
    image = solve(A@A.T,delta[:,:-1].T,assume_a='pos').T@A
    if not np.allclose(image@D.T,delta,atol=1.e-10,rtol=0.):
        raise ArithmeticError('wrong potential')
    return image


def support(data):
    D,delta,n,peers = [data[k] for k in ('D','delta','n','peers')]
    image = potential(data)
    local = n[np.nonzero(D)[1].reshape(len(D),3)]
    cos = (local*np.roll(local,1,axis=1)).sum(axis=2)
    sin2 = float(np.min(1-cos*cos))
    calls = (delta!=0)&np.all(delta[:,:,None]+delta[:,peers]!=0,axis=2)
    ids = np.column_stack(np.nonzero(calls))
    witness = None
    if len(ids):
        t,h = ids[0]
        witness = dict(write=int(t+1),home=int(h),change=int(delta[t,h]),peers=peers[h].tolist(),
                       changes=delta[t,peers[h]].tolist())
    return dict(changes=int(np.count_nonzero(delta)),required=float((image*image).sum()/6),
                simple=float(np.sum(delta**2)/36),witnesses=len(ids),first=witness,
                min_sine2=sin2, paper_gap=sin2/(18*144) if len(ids) else None,
                gaussian_gap=.75*sin2/(18*144) if len(ids) else None)


def contrast(X,Y,U,H):
    """X is a noisy current, Y is an independently measured electric increment."""
    V = U+6*np.eye(len(U))
    R = Y-X
    # Conditional on their common mean, M and R are independent under balance.
    M = X+R@solve(V,U,assume_a='pos')
    G = np.einsum('ti,ti,ik->k',R,M,H)
    cov = H.T@((M.T@M)*V)@H
    return G,cov


def statistic(items):
    a = sum(d[0] for d in items)
    V = sum(d[1] for d in items)
    z = float(a@np.linalg.solve(V,a))
    return dict(chi2=z,upper=float(chi2.sf(z,len(a))),scalar=float(a[0]/sqrt(V[0,0])),
                score=a.tolist(),covariance=V.tolist())


def panel(data):
    X,Y,J,U,n = [data[k] for k in ('X','Y','J','U','n')]
    H = np.column_stack([np.ones(len(n)),surface.harmonics(n)])
    variants = dict(original=(X,U),reverse=(-X,U),without_transfer=(X-J,U),
                    without_loop=(J,U*0.))
    rows = {label:contrast(p,Y,C,H) for label,(p,C) in variants.items()}
    required = potential(data)
    controls = np.array([[np.sum(required*Y),6*np.sum(required**2)],
                         [np.sum((X-J)*(Y-J)),6*np.sum((X-J)**2)]])
    # All strengths in nats of endpoint report relative entropy.
    strengths = {name:(a.sum(axis=0)@H)/6 for name,a in
                 [('source',X*X-np.diag(U)),('electric',Y*Y-6),('cross',X*Y)]}
    return dict(rows=rows,strengths=strengths,n=X.size,raw=float(np.sum(X**2)),controls=controls,
                time=len(Y),cost=float(np.sum(Y**2)/6),
                tr=float(len(Y)*np.trace(U)),tr2=float(len(Y)*np.sum(U*U)),
                top=float(np.linalg.eigvalsh(U)[-1]),control=float(np.sum(data['cancel']**2)/6),
                nc=data['cancel'].size)


def electric_interval(dof,cost,tail):
    def inverse(t):
        def f(a):
            return ncx2.cdf(cost,dof,a)-t
        if f(0.)<=0:
            return 0.
        return float(brentq(f,0.,cost+10*dof))
    return [inverse(1-tail),inverse(tail)]


def source_interval(raw,tr,tr2,top,tail):
    """Gaussian quadratic form bounds using the largest eigenvalue."""
    t = -log(tail)
    def root(side):
        def f(s):
            return s+tr-raw+side*2*sqrt(t*(tr2+2*top*s))+max(0,side)*2*top*t
        if f(0.)>=0:
            return 0.
        return float(brentq(f,0.,raw+tr+100*top*t)/6)
    return [root(1),root(-1)]


def combine(group):
    def total(k):
        return sum(d[k] for d in group)
    # Combined coverage at least 95 percent for the two totals in this group.
    tail = .0125
    strength = {k:sum(d['strengths'][k] for d in group).tolist() for k in group[0]['strengths']}
    checks = {k:statistic([d['rows'][k] for d in group]) for k in group[0]['rows']}
    (p,v),(r,w) = total('controls')
    controls = dict(gauss_gain=float(6*p/v),gauss_se=float(6/sqrt(v)),
                    no_transfer_z=float(p/sqrt(v)),no_loop_z=float(r/sqrt(w)))
    return dict(n=total('n'),time=total('time'),strength=strength,
                electric=electric_interval(total('n'),total('cost'),tail),
                source=source_interval(total('raw'),total('tr'),total('tr2'),
                                       max(d['top'] for d in group),tail),
                cancel=dict(n=total('nc'),chi2=total('control'),
                            upper=float(chi2.sf(total('control'),total('nc')))),
                tests=checks,controls=controls)


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    records = {k:receive(k,row) for k,row in manifest.items()}
    checks = {k:support(v) for k,v in records.items()}
    p = {k:panel(v) for k,v in records.items()}
    labels = {'all':list(p),'L1':[k for k in p if k.startswith('L1')],
              'L2':[k for k in p if k.startswith('L2')],'shorter':[k for k in p if k!='L2-6093']}
    return dict(charge=checks,measurements={k:combine([p[j] for j in keys]) for k,keys in labels.items()})


if __name__=='__main__':
    data = report()
    (HERE/'overlap_power.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for key,d in data['measurements'].items():
        print(key,d['n'],d['electric'],d['source'],[round(v[0],2) for v in d['strength'].values()])
        print(d['cancel'],[round(v['chi2'],3) for v in d['tests'].values()])
    for key,row in data['charge'].items():
        print(key,row['witnesses'],round(row['required'],3),row['first'])
