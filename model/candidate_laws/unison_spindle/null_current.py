"""Test a displaced half-line quantum current on actual paired electric reports."""
import json
from math import pi, sqrt

import numpy as np
from scipy.linalg import eigh, eigvalsh, toeplitz
from scipy.optimize import brentq
from scipy.stats import chi2

from . import boundary, spacing, thermal
from .clock import HERE

GAINS = dict(zero=0., paper=1., radial=1/(4*pi), radial256=1/(4*pi*256),
             bulk=1/(16*pi*pi), bulk256=1/(16*pi*pi*256))


def correlations(rate, length, order=64):
    """Covariances in current units for the test 21 s² (1-s)² per interval."""
    x, weights = np.polynomial.legendre.leggauss(order)
    z = .5*(x+1)
    kernel = .5*weights*.7*(1-z)**5*(1+5*z+9*z*z+5*z**3+z**4)
    def positive(r):
        if not rate:
            return 1/r**2
        t = rate*r
        return rate**2 * np.exp(-t)/np.expm1(-t)**2
    def regular(x):
        # Subtract the singular flat kernel analytically near the diagonal.
        t = x*rate
        out = rate**2*(1/12-t*t/240+t**4/6048-t**6/172800)
        big = t>.03
        out[big] = 1/x[big]**2-positive(x[big])
        return out
    diag = 49/8+2*kernel@regular(z)
    n = np.arange(1,length)[:,None]
    off = -(positive(n+z)+positive(n-z))@kernel
    return np.r_[diag,off]


def pair(d):
    """Average the two electric measurements unless the second is absent."""
    y = d['close'].copy()
    y[:-1] = .5*(y[:-1]+d['opening'][1:])
    var = np.full(len(y),1.5)
    var[-1] = 3.
    return y,var


def first(key):
    info, data, _, _ = spacing.receive(HERE/'records'/key)
    _, residual = thermal.band_inputs(info,data)
    T = len(residual)//3
    # Use the next opening only when it also belongs to the forecast window.
    y = sqrt(3)*residual[2::3]
    y[:-1] = .5*(y[:-1]+sqrt(3)*residual[3::3])
    var = np.full(T,1.5)
    var[-1] = 3.
    return y,var


def blocks(key, d, initial=False):
    """All results expressed as increments. The first difference is invertible."""
    y,v = first(key) if initial else pair(d)
    diff = np.eye(len(y))-np.eye(len(y),k=-1)
    residual = diff@y
    cov = (diff*v)@diff.T
    if initial:
        return [(residual,cov)]
    residual -= d['j']-d['loop']
    return [(residual[:,s],cov+np.eye(len(y))*d['alpha'][s][0]*d['k'][s][0]**2/3)
            for s in thermal.BANDS]


def diagonal(test, C):
    residual, V = test
    lam, Q = eigh(C,V)
    if lam[0]<=0:
        raise ArithmeticError('nonpositive input covariance')
    return np.repeat(lam,residual.shape[1]), (Q.T@residual).ravel()**2


def score(blocks):
    lam = np.concatenate([x[0] for x in blocks])
    energy = np.concatenate([x[1] for x in blocks])
    def statistic(scale):
        return float(np.sum(energy/(1+scale*lam)))
    def verdict(scale):
        val = statistic(scale)
        gain = .5*(statistic(0.)-val-np.log1p(lam*scale).sum())
        return dict(chi2=val,lower=float(chi2.cdf(val,len(lam))),gain=float(gain))
    threshold = chi2.ppf(.025,len(lam))
    high = max(1.,statistic(0.)/threshold/min(lam))
    limit = brentq(lambda x:statistic(x)-threshold,0.,high) if statistic(0.)>threshold else None
    return dict(n=len(lam),upper=limit,models={k:verdict(s) for k,s in GAINS.items()})


def comparison(eigenvalues):
    # Full calibrated electric law at fixed latent means, all eight modes.
    # Affinity squared per eigenvalue is sqrt(1+x)/(1+x/2).
    lam = np.concatenate(eigenvalues)
    def distance(gain):
        x = lam*gain
        log_affinity_sq = -.5*np.log1p(x*x/(4*(1+x))).sum()
        return sqrt(-np.expm1(log_affinity_sq))
    limit = brentq(lambda c:distance(c)-.01,0.,1.,xtol=1.e-16)
    return dict(variation={k:distance(g) for k,g in GAINS.items()}, at_one_percent=limit)


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    data = {k:boundary.read(k,v) for k,v in manifest.items()}
    early = {k:blocks(k,d,True) for k,d in data.items()}
    full = {k:blocks(k,d) for k,d in data.items()}
    result = {}
    for name, rate in dict(**boundary.CURVATURE,independent=None).items():
        targets, spectrum = {}, []
        c = correlations(rate, max(len(v['j']) for v in data.values())) if rate is not None else None
        for label,sets in [('forecast',early),('measured',full)]:
            panels = {}
            for k,items in sets.items():
                n = len(items[0][0])
                C = toeplitz(c[:n]) if rate is not None else np.eye(n)*result['hand']['head'][0]
                panels[k] = [diagonal(item,C) for item in items]
                if label=='measured':
                    y,v = pair(data[k])
                    L = np.tri(len(y))/np.sqrt(v)[:,None]
                    spectrum.append(np.repeat(eigvalsh(L@C@L.T),8))
            targets[label] = {p or 'all':score([item for k,items in panels.items() if k.startswith(p)
                                                for item in items]) for p in ('L1','L2','')}
        result[name] = dict(**targets, full=comparison(spectrum),
                            head=c[:6].tolist() if rate is not None else None)
    return result


if __name__ == '__main__':
    rows = report()
    (HERE/'null_current.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
    for name,r in rows.items():
        print(name, r['head'])
        for label in ('forecast','measured'):
            vals = r[label]['all']
            print(label,vals['n'],vals['upper'],[round(e['gain'],3) for e in vals['models'].values()])
        print(r['full'])
