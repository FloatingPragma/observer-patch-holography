"""Time-varying optical conversion on the eight delivered Loom histories."""
import heapq
import json

import numpy as np
from numpy.polynomial import Polynomial
from scipy.linalg import solve

from ..unison_dwell.read import receive
from . import balance, clock_fit as cf
from .law import HERE, BOOKINGS
from .score import WINDOW

GROWTH = (0.25, 0.5, 1., 2., 4.)
DOMAIN = (-3., .75)  # gamma = 1 - 1/G


def clock(gamma):
    """Integral of 1/(1-gamma t/T), and derivative with respect to gamma."""
    if gamma >= 1:
        raise ValueError('clock endpoint')
    t = np.arange(WINDOW+1, dtype=float)
    u = t/WINDOW
    if abs(gamma) < 1.e-4:
        # Six terms keep the removable singularity at zero well conditioned.
        x = gamma*u
        a = sum(x**j/(j+1) for j in range(6))
        b = sum(j*x**(j-1)/(j+1) for j in range(1,6))
        return t*a, t*u*b
    a = -WINDOW*np.log1p(-gamma*u)/gamma
    return a, (t/(1-gamma*u)-a)/gamma


def phase(rows, gamma):
    values, _ = clock(gamma)
    v = rows['write']
    return values[v]-values[v-rows['age']]


def upper_bound(rows):
    """Log-score upper enclosure on [theta0,theta1] x [g0,g1]."""
    end = rows['write']
    start = end-rows['age']
    base = np.where(rows['plus'], rows['offset'], 1-rows['offset'])
    cross = np.where(rows['plus'], rows['cross'], -rows['cross'])
    amplitude = abs(cross)
    u = end/WINDOW

    def high(theta0, theta1, g0, g1):
        theta, gamma = (theta0+theta1)/2, (g0+g1)/2
        r, s = (theta1-theta0)/2, (g1-g0)/2
        a, b = clock(gamma)
        f, slope = a[end]-a[start], b[end]-b[start]
        z = cross*np.exp(-1j*theta*f)
        p = base+z.real
        if np.any(p <= 0):
            raise ArithmeticError('nonpositive sign probability')
        # Taylor remainder of the phase, including the mixed derivative.
        denom = np.minimum(1., 1.-g1*u)
        remainder = rows['age']*(r*s*u/denom**2 + theta*s*s*u*u/denom**3)
        width = r*f+s*theta*slope+remainder
        coarse = np.log(np.minimum(base+amplitude, p+amplitude*width)).sum()
        score = z.imag/p
        tangent = (np.log(p).sum()+r*abs(score@f)+s*theta*abs(score@slope)
                   +abs(score)@remainder+.5*(amplitude/p)@(width**2))
        return float(min(coarse, tangent))
    return high


def sign_test(rows, reference, depth=12):
    high = upper_bound(rows)
    baseline = cf.score(rows, reference)
    minimum = baseline+np.log(.05)-1e-7

    def edge(direction):
        queue = [(0., 0, 0., 2*np.pi, *DOMAIN)]
        while queue:
            _, neg, a, b, lo, hi = heapq.heappop(queue)
            if high(a,b,lo,hi) < minimum:
                continue
            if neg == -depth:
                return float(1/(1-(lo if direction == 1 else hi)))
            for x,y in ((a,(a+b)/2), ((a+b)/2,b)):
                for u,v in ((lo,(lo+hi)/2), ((lo+hi)/2,hi)):
                    heapq.heappush(queue, (u if direction == 1 else -v, neg-1, x,y,u,v))
        raise ArithmeticError('missing constant calibration')

    controls = {}
    for g in GROWTH:
        gamma = 1-1/g
        exp = phase(rows, gamma)
        design = np.empty(len(rows), dtype=[('age',float), ('plus',bool),
                                            ('offset',float), ('cross',complex)])
        for field in ('plus','offset','cross'):
            design[field] = rows[field]
        design['age'] = exp
        ll, upper = cf.curve(design, cf.GRID)
        # A near-zero event probability can give a loose tangent in an
        # isolated cell. Refine all cells with unresolved upper scores.
        best = float(ll.max())
        pending = [(max(0., (k-.5)*cf.DT), (k+.5)*cf.DT, 0)
                   for k in np.flatnonzero(upper > best)]
        pending.append((2*np.pi-cf.DT/2, 2*np.pi, 0))
        while pending:
            lower, upper_angle, level = pending.pop()
            ceiling = high(lower, upper_angle, gamma, gamma)
            if ceiling > best+.0001 and level < 8:
                mid = (lower+upper_angle)/2
                pending.extend([(lower,mid,level+1),(mid,upper_angle,level+1)])
            else:
                best = max(best, ceiling)
        controls[str(g)] = dict(best_opening=float(ll.argmax()*cf.DT),
                                gain_lower=baseline-best)
    return dict(signs=len(rows), reference=float(reference),
                depth=depth, outer=[edge(1), edge(-1)], controls=controls)


def products(j, o, c, z, B):
    """Closing-weighted contrasts of increments with the measured force."""
    t = WINDOW-1
    L = np.tri(t)
    W = c[:t]-L@j[:t]
    u = L.T@solve(np.eye(t)+.25*L@L.T, W, assume_a='pos')
    diff = np.eye(t)-np.eye(t,k=-1)
    # o[1:] is an independent measurement of the preceding closure.
    # Initial mean electric signal is zero in this preparation.
    a = np.sum(u*(diff@o[1:t+1]-j[:t]), axis=1)
    b = -np.sum((u@B)*z[:t], axis=1)
    V = (u@u.T)*(diff@diff.T)/balance.S
    U = np.sum((u@B)**2, axis=1)*balance.ALPHA/balance.S
    return a,b,V,U


def trial(key, book):
    info, tape, signs, receipt = receive(HERE/'records'/key)
    if receipt != book[key]['receipts'] or info['passes'] < WINDOW:
        raise ValueError('different delivery or incomplete window')
    D,_,j,_,_,_,o,c,z,_ = balance.observations(info, tape, signs)
    C = balance.loops(info,D)
    B = C*(6/abs(C).sum(axis=0))
    return products(j,o,c,z,B)


def stats(arrays, g):
    a,b,V,U = arrays
    f = np.diff(clock(1-1/g)[0])[:-1]
    M = np.column_stack((np.ones(len(a)), np.linspace(-1,1,len(a))))
    return M.T@a, M.T@(f*b), M.T@V@M, M.T@((U*f*f)[:,None]*M)


def field_test(arrays, g):
    """Profile a two-dimensional Gaussian contrast over all nonnegative gains."""
    a,b,V,U = stats(arrays,g)
    if min(np.linalg.eigvalsh(V).min(),np.linalg.eigvalsh(U).min()) <= 0:
        raise ValueError('singular field design')
    y,z = [Polynomial(pair) for pair in zip(a,-b,strict=True)]
    x,c,d = [Polynomial([V[i,j],0,U[i,j]]) for i,j in [(0,0),(0,1),(1,1)]]
    num, den = d*y*y+x*z*z-2*c*y*z, x*d-c*c
    roots = (num.deriv()*den-den.deriv()*num).roots()
    gains = [0.] + [float(r.real) for r in roots if abs(r.imag)<1.e-6 and r.real>0]
    def chi(k):
        v = a-k*b
        return float(v@np.linalg.solve(V+k*k*U,v))
    values = [chi(k) for k in gains]+[float(b@np.linalg.solve(U,b))]
    best = int(np.argmin(values))
    return dict(gain=(gains+[None])[best], chi2=values[best],
                upper_p=float(np.exp(-values[best]/2)))


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    keys = [f'L{l}-{s}' for l,s in BOOKINGS]
    train, test = [[k for k in keys if k.startswith(prefix)] for prefix in ('L1','L2')]
    rows = {k:cf.observations(k,book) for k in keys}
    clean = {k:cf.observations(k,book,independent=True) for k in keys}
    ref = cf.fit(np.concatenate([rows[k] for k in train]))['theta']
    ref_clean = cf.fit(np.concatenate([clean[k] for k in train]))['theta']
    fields = {k:trial(k,book) for k in test}
    omit = max(test,key=lambda k:book[k]['writes'])
    out = dict(window=WINDOW, omit=omit,
               receipts={k:book[k]['receipts'][0]['active_sha256'] for k in keys})
    for name, subset in [('L2',test), ('shorter',[k for k in test if k!=omit])]:
        panel = np.concatenate([rows[k] for k in subset])
        direct = np.concatenate([clean[k] for k in subset])
        sums = tuple(sum(x) for x in zip(*(fields[k] for k in subset),strict=True))
        out[name] = dict(replay=sign_test(panel,ref),
                         independent=sign_test(direct,ref_clean),
                         field={str(g):field_test(sums,g) for g in GROWTH})
    return out


if __name__ == '__main__':
    (HERE/'expansion.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
