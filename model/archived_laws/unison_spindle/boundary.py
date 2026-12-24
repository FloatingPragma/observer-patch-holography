"""Check a necessary relation between two traces of a regular spherical wave."""
import json
from math import asinh, ceil, log, pi, sqrt

import numpy as np
from scipy.linalg import eigh
from scipy.stats import chi2

from . import spacing, thermal
from .clock import HERE, LOW
from ..unison_loom import surface

CURVATURE = dict(hand=2*pi*LOW/log(3), flat=0., slow=.0001)
NODES, WEIGHTS = np.polynomial.legendre.leggauss(32)


def radial(t, b, K, degree):
    """Compact regular solution, and optical derivative at fixed time."""
    if K:
        a = np.sinh(K*b)/K
        w = 2*(np.sinh(.5*K*(b+t))/K)*(np.sinh(.5*K*(b-t))/K)/a
        slope = 1-K/np.tanh(K*b)*w
    else:
        w = (b*b-t*t)/(2*b)
        slope = 1-w/b
    return w**degree, degree*w**(degree-1)*slope


def geometry(level, K):
    a = sqrt(20*4**level*6*sqrt(3)/(16*pi))
    b = asinh(K*a)/K if K else a
    scale = sqrt(1+(K*a)**2)
    offsets = dict(reduced=0., optical=scale/a, physical=1/(a*scale))
    return b, offsets


def stencil(level, K, degree, shift=0., pulse=False):
    b, _ = geometry(level, K)
    n = ceil(2*b+2*abs(shift))
    centre = n/2+shift
    j = np.arange(n)
    lo = np.maximum(-b, j-centre)
    hi = np.minimum(b, j+1-centre)
    if np.min(hi-lo) <= 0:
        raise ArithmeticError('unused cell')
    points = .5*((lo+hi)[:, None]+(hi-lo)[:, None]*NODES)
    W, R = [.5*(hi-lo)*(v@WEIGHTS) for v in radial(points,b,K,degree)]
    # For a continuous linear interpolation, dG/dt is a finite difference.
    # In a nearest-sample hold the jumps are at half labels instead.
    if pulse:
        V = radial(np.clip(j+.5-centre,-b,b),b,K,degree)[0]
    else:
        V = W
    return W, R, np.r_[-V,0.] + np.r_[0., V]


def read(key, expected):
    info, data, _, receipts = spacing.receive(HERE/'records'/key)
    if receipts != expected['receipts']:
        raise ValueError('disagreement')
    frame = surface.frame(info)
    d = surface.forcing(info, data, frame)
    close = data['close']@frame['P']
    opening = ((data['lo']+data['hi'])/2)@frame['P']
    return dict(level=info['level'], active=receipts[0]['active_sha256'],
                opening=opening, close=close, loop=frame['k']*d['g']/3,
                k=frame['k'], alpha=frame['alpha'], j=d['j'], x0=d['x0'])


def sample(data, degree, K, shift=0., pulse=False, opening=False):
    W,R,V = stencil(data['level'], K, degree, shift, pulse)
    n = len(W)
    part = thermal.BANDS[degree-1]
    k = data['k'][part][0]
    alpha = data['alpha'][part][0]
    y = data['opening'][1:] if opening else data['close'][:-1]
    force = data['loop']
    starts = np.arange(0,len(force)-n,n+1)
    v = y[starts[:,None]+np.arange(n),part]
    g = force[starts[:,None]+np.arange(n+1),part]
    raw = np.column_stack([(W@v).ravel(),(R@v).ravel(),(V@g).ravel()])
    cov = 3*np.array([[W@W, W@R, 0.], [W@R, R@R, 0.],
                      [0., 0., alpha*(k/3)**2*(V@V)]])
    return cov, raw, starts


def score(gram, cov, count, offsets):
    def fit(rows):
        m = np.array(rows, float)
        lam, vec = eigh(m@gram@m.T, m@cov@m.T)
        v = vec[:,0]@m
        return dict(chi2=float(lam[0]), ratio=float(lam[0]/count),
                    upper=float(chi2.sf(lam[0], count)),
                    coefficients=(v*np.sign(v[np.argmax(abs(v))])).tolist())
    fixed = {name: fit([[-offset,1.,-1.]]) for name,offset in offsets.items()}
    varied = {name: fit([[-offset,1.,0.],[0.,0.,1.]]) for name,offset in offsets.items()}
    return dict(n=count, fixed=fixed, varying_gain=varied, free=fit(np.eye(3)),
                loop_only=fit([[0.,0.,1.]]), velocity_only=fit([[1.,0.,0.]]))


def check(all_data, level, K, degree, **kwargs):
    panels = {k:sample(v, degree, K, **kwargs) for k,v in all_data.items() if v['level']==level}
    cov = next(iter(panels.values()))[0]
    if not all(np.allclose(cov,d[0], rtol=1.e-12, atol=1.e-13) for d in panels.values()):
        raise ValueError('different detector calibration')
    rows = np.concatenate([d[1] for d in panels.values()])
    b, offsets = geometry(level,K)
    if not len(rows):
        raise ValueError('empty test')
    gram = rows.T@rows
    return dict(b=b, windows={k:d[2].tolist() for k,d in panels.items()},
                gram=gram.tolist(), covariance=cov.tolist(),
                **score(gram,cov,len(rows), offsets))


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    data = {k:read(k,v) for k,v in manifest.items()}
    studies = {}
    for level in (1,2):
        for degree in (1,2):
            studies[f'L{level}_l{degree}'] = group = {}
            for label, K in CURVATURE.items():
                for variant, kwargs in (('original',{}), ('second',dict(opening=True)),
                                        ('hold',dict(pulse=True)), ('shift',dict(shift=.25))):
                    group[f'{label}_{variant}'] = check(data,level,K,degree,**kwargs)
    return dict(inputs={k:d['active'] for k,d in data.items()}, studies=studies)


if __name__ == '__main__':
    data = report()
    (HERE/'boundary.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for study, runs in data['studies'].items():
        for key, d in runs.items():
            if 'original' not in key:
                continue
            print(study, key, d['n'], 'fixed',*[round(z['ratio'],2) for z in d['fixed'].values()],
                  'varied', *[round(z['ratio'],2) for z in d['varying_gain'].values()],
                  'free', round(d['free']['ratio'],2), round(d['free']['upper'],5),
                  'loop',round(d['loop_only']['ratio'],2))
