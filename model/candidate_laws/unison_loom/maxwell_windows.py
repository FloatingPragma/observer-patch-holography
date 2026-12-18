"""A conditional coherent Maxwell model on a finite set of receiving windows."""
import json
from math import comb, log

import numpy as np
from scipy.linalg import solve_triangular

from . import maxwell_sky as mx
from .balance import S, H
from .law import HERE
from .score import WINDOW
from .reader import replay
from .latency import packet
from ..chime import sphere

RATES = dict(flat=0., slow=.0001)
PERIOD = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']/log(3.)
WIDTH = PERIOD/24
I = (1296*log(3)-1920*log(2))/24


def optical(t,gamma):
    return PERIOD*(t if gamma==0 else -np.expm1(-gamma*t)/gamma)


def series():
    # Even moments of eight centred uniforms of width one.
    m = np.zeros(19)
    m[0] = 1.
    for _ in range(8):
        m = np.array([sum(comb(2*k,2*j)*m[k-j]/(4**j*(2*j+1)) for j in range(k+1))
                      for k in range(len(m))])
    return np.array([comb(2*k+3,3)*x for k,x in enumerate(m)])


COEFF = series()


def kernel(d):
    """Positive cross correlation of two disjoint cubic spline probes."""
    if np.min(d)<11:
        raise ValueError('outside the separation bound')
    return 6/I/d**4*np.polynomial.polynomial.polyval(1/d**2,COEFF)


def covariance(t,gamma):
    centres = optical(np.arange(t*2)/2+.25,gamma)
    dist = np.abs(centres[:,None]-centres[None,:])/WIDTH
    R = np.eye(t*2)
    ix = ~np.eye(t*2,dtype=bool)
    R[ix] = kernel(dist[ix])
    return R


def bound(n):
    # I>3.8, D>11, |U|<=4, E U²=2/3. Use the integral bounds on zeta.
    b = 6/(3.8*11**4)*(1+((11/7)**4-1)/24)
    rho = 2*b*4/3
    sq = 2*n*b*b*8/7
    return dict(offdiagonal=b,row=rho,norm2=sq,tv=np.sqrt(sq/8)/(1-rho))


def sequence(o,c):
    return np.stack((o,c),axis=1).reshape(-1,c.shape[1])


def repeated(x):
    return sequence(np.vstack([np.zeros_like(x[:1]),x[:-1]]),x)


def calibrated(key):
    """No target electric measurement or loop report in the short drive."""
    info,tape,_,j,_,_,_,B = packet(key)
    n = len(info['faces'])
    code = sphere._codes(info).reshape(n,-1,3)
    mask = np.any(code//27!=code//3%3,axis=2).T
    z = (tape['lo']-tape['hi'])/2
    loop = replay(info,dict(lo=z,hi=-z),mask,stop=WINDOW)['loop']
    kick = (2*loop[:,:,1]-3*loop[:,:,3])/5
    W = mx.instrument(info)[0]
    return np.cumsum((j[:len(loop)]-H*kick@B.T)@W,axis=0)


def score(x,cov):
    L = np.linalg.cholesky(cov)
    z = solve_triangular(L,x,lower=True)
    return dict(n=x.size,loss=np.sum(z**2),penalty=x.shape[1]*np.log(L.diagonal()).sum())


def forecasts(d,mean,gamma):
    n,t = len(mean),len(d.closing)
    y = sequence(d.opening,d.closing)
    R = covariance(t,gamma)
    short = score(np.sqrt(S)*(y[:2*n]-repeated(mean)),R[:2*n,:2*n])
    # Include loop errors, which contribute to all subsequent windows.
    U = repeated(np.tri(t))
    errors = y-repeated(d.forecast)
    full = [score(np.sqrt(S)*errors[:,b],R+S*d.var[b][0]*(U@U.T)) for b in mx.BANDS.values()]
    return dict(short=short,full=dict(n=y.size,loss=sum(r['loss'] for r in full),
                                      penalty=sum(r['penalty'] for r in full)),
                vacuum_adjacent=[R[0,1],R[-2,-1]],
                norm2=float(16*np.sum((R-np.eye(2*t))**2)))


def distinguish(t):
    R,F = (covariance(t,g) for g in RATES.values())
    # Eigenvalues of a perturbation around identity, for stable KL.
    L = np.linalg.cholesky(R)
    Z = solve_triangular(L,F-R,lower=True)
    e = np.linalg.eigvalsh(solve_triangular(L,Z.T,lower=True))
    return float(16*np.sum(e-np.log1p(e))/2)


def separation(n):
    # At lag j, 11j <= D_slow <= D_flat = 12j and D_flat - D_slow <= .198j.
    # The derivative of the kernel is bounded by a positive fifth inverse moment.
    b = 24*.198/(3.8*11**5)*(1+((11/7)**5-1)/24)
    rho = bound(n)['row']
    norm = b*np.sqrt(2*n*8/7)/(1-rho)
    return dict(analytic_tv=norm/np.sqrt(8)/(1-norm))


def gradient_pairs(d):
    # End loads give an exact conditional mean for this half of the menu.
    x = np.sqrt(S)*(sequence(d.opening,d.closing)-repeated(d.gains))[:,:8]
    return dict(products=float(np.sum(x[::2]*x[1::2])),n=int(x.size//2))


def run():
    rows = {}
    for key in mx.KEYS:
        d = mx.read(key)
        mean = calibrated(key)
        y = sequence(d.opening,d.closing)[:2*len(mean)]
        def classic(q):
            return score(np.sqrt(S)*(y-repeated(q)),np.eye(len(y)))['loss']
        rows[key] = dict(slow_kl_vs_flat=distinguish(len(d.closing)),pairs=gradient_pairs(d),
                         classical=classic(mean),no_ring=classic(d.gains[:len(mean)]),
                         **{k:forecasts(d,mean,g) for k,g in RATES.items()})
    n = sum(r['flat']['full']['n'] for r in rows.values())
    out = dict(period=PERIOD,width=WIDTH,I=I,analytic=bound(n),histories=rows)
    kl = sum(r['slow_kl_vs_flat'] for r in rows.values())
    out['geometry'] = dict(**separation(n),slow_kl_vs_flat=kl,pinsker=np.sqrt(kl/2))
    size = sum(r['pairs']['n'] for r in rows.values())
    out['adjacent'] = dict(n=size,mean=sum(r['pairs']['products'] for r in rows.values())/size,
                           native_sd=1/np.sqrt(size))
    for group in ['L1','L2','all']:
        records = [r for k,r in rows.items() if group=='all' or k.startswith(group)]
        base = sum(r['classical'] for r in records)
        drop = sum(r['no_ring'] for r in records)
        b = out[group] = dict(classical=base,no_ring=drop)
        for name in RATES:
            b[name] = {}
            for version in ('short','full'):
                seq = [r[name][version] for r in records]
                res = mx.statistic(sum(x['loss'] for x in seq),sum(x['n'] for x in seq))
                if version=='short':
                    res['nats_vs_independent'] = (base-res['chi2'])/2-sum(x['penalty'] for x in seq)
                b[name][version] = res
    return out


if __name__=='__main__':
    doc = run()
    (HERE/'maxwell_windows.json').write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print(doc['analytic'],doc['I'],doc['period'])
    for k in ('all','L2'):
        print(k,doc[k])
