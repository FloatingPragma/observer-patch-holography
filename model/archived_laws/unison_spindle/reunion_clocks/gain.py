"""Estimate an impulse per unit of loop response, retaining both meter errors."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import ndtri

from ...unison_loom import balance

GROUPS = ('home', 'traveller', 'quiet', 'crossing', 'vacancy', 'double')
PAIRS = (('traveller', 'home'), ('quiet', 'crossing'), ('vacancy', 'double'))
GUIDES = ('predicted', 'openings')
# Half the risk for simple readings, half for the ratios with local gains.
Z = -ndtri(.0005/(2*len(GUIDES)*len(GROUPS)))
PRICES = 2.**np.arange(1, 11)
TAIL = np.log(2*len(GUIDES)*len(PAIRS)*len(PRICES)/.0005)


def groups(rows):
    role = rows['role']
    active = abs(role) == 2
    return dict(home=abs(role) == 1, traveller=active,
                quiet=active & ~rows['moving'], crossing=active & rows['moving'],
                vacancy=role == -2, double=role == 2)


@dataclass
class Projection:
    count: int
    weights: csr_matrix
    levels: csr_matrix
    x: np.ndarray
    y: np.ndarray


def project(rows, keep, guide, edges):
    """Centre within each contact. The two guides use different electric data."""
    time, edge = rows['time'][keep], rows['edge'][keep]
    counts = np.bincount(edge, minlength=edges)

    def collect(v):
        return np.bincount(edge, weights=v, minlength=edges)

    if guide == 'predicted':
        w = rows['guide'][keep]
        value = (rows['opening'][keep]+rows['closing'][keep])/2
        variance = 1.5
    elif guide == 'openings':
        w = rows['opening'][keep]
        value = rows['closing'][keep]
        variance = 3.
    else:
        raise ValueError('unknown force guide')
    w = w-(collect(w)/np.maximum(counts, 1))[edge]
    w /= np.sqrt(1+collect(w*w))[edge]
    np.testing.assert_allclose(collect(w), 0., rtol=0., atol=1.e-10)
    shape = (int(rows['time'].max())+2, edges)
    weights = csr_matrix((w, (time, edge)), shape)
    if weights.nnz != len(w):
        raise ValueError('reused impulse')
    # A level is used with opposite signs in successive differences.
    levels = (weights-csr_matrix((w, (time+1, edge)), shape))*np.sqrt(variance)
    return Projection(len(w), weights, levels, collect(w*value), collect(w*rows['force'][keep]))


def covariance(a, b, rings):
    """Electric cross covariance is diagonal. Two contacts may use the same loop."""
    x = np.asarray(a.levels.multiply(b.levels).sum(axis=0)).ravel()
    y = (a.weights.T@b.weights).toarray()*rings
    return x, y


def possible(conditions):
    """Outer bounds for r >= 0. Test v=r/(1+r) on closed cells in [0,1]."""
    v = np.linspace(0., 1., 65537)
    a = 1-v
    keep = np.ones(len(v)-1, dtype=bool)
    for left, right, xx, xy, yy, p, q in conditions:
        # The excess over the allowance is concave on each sign.
        gap = a*left-v*right
        allowance = xx*a*a-2*xy*a*v+yy*v*v+p*a+q*v
        for sign in (-1, 1):
            exclude = sign*gap > allowance+1.e-7
            keep &= ~(exclude[:-1] & exclude[1:])
    return bands(v, keep)


def bands(v, keep):
    """Map all runs of retained cells back to rates. None denotes infinity."""
    change = np.diff(np.r_[False, keep, False].astype(int))

    def ratio(i):
        return None if v[i] == 1 else float(v[i]/(1-v[i]))

    return [[ratio(i), ratio(j)] for i, j in zip(np.flatnonzero(change == 1),
                                                  np.flatnonzero(change == -1), strict=True)]


def simple(p, cov):
    x, y = p.x.sum(), p.y.sum()
    vx, vy = (v.sum() for v in cov)
    if vx <= 0 or vy <= 0:
        raise ValueError('empty field comparison')
    # Invert the squared Gaussian test. Its excess has a potentially
    # positive second derivative, so use the exact Fieller quadratic.
    a = y*y-Z**2*vy
    b = x*y
    c = x*x-Z**2*vx
    if a > 0 and b*b >= a*c:
        radius = np.sqrt(b*b-a*c)
        region = [] if b+radius < 0 else [[max(0., float((b-radius)/a)), float((b+radius)/a)]]
    else:
        # A weak denominator may leave the arbitrarily fast branch.
        region = unbounded(a, b, c)
    return dict(n=p.count, contacts=int(np.count_nonzero(cov[0])),
                impulse_z=float(x/np.sqrt(vx)), loop_z=float(y/np.sqrt(vy)), rate=region)


def unbounded(a, b, c):
    """All nonnegative solutions of a*r²-2*b*r+c <= 0 when a <= 0."""
    if a > 0:
        return []
    if a == 0:
        if b > 0:
            return [[max(0., float(c/(2*b))), None]]
        if b < 0:
            return [[0., float(c/(2*b))]] if c <= 0 else []
        return [[0., None]] if c <= 0 else []
    if b*b <= a*c:
        return [[0., None]]
    radius = np.sqrt(b*b-a*c)
    lo, hi = (b+radius)/a, (b-radius)/a
    return ([[0., float(lo)]] if lo >= 0 else [])+[[max(0., float(hi)), None]]


def product(a, b, aa, ab, bb):
    """Compare x_a y_b to x_b y_a under an arbitrary gain per contact."""
    da, ca = aa
    db, cb = bb
    dab, cab = ab

    def term(u, v, d, c):
        value = u.x@v.y
        gradient = np.sum(d*v.y**2)+u.x@c@u.x
        root = np.sqrt(d)
        # Maximum absolute row sum bounds the top eigenvalue.
        norm = np.sqrt(np.max(root*(abs(c)@root)))
        return value, gradient, norm

    left, xx, la = term(a, b, da, cb)
    right, yy, lb = term(b, a, db, ca)
    xy = np.sum(dab*a.y*b.y)+b.x@cab@a.x
    cuts = [(left, right, xx/(2*p), xy/(2*p), yy/(2*p),
             TAIL*(p+la), TAIL*(p+lb)) for p in PRICES]
    return dict(contacts=int(np.count_nonzero(da*db)), products=[float(left), float(right)],
                gradient=[float(xx), float(xy), float(yy)], hessian=[float(la), float(lb)],
                ratio=possible(cuts))


def estimate(rows, b, guide):
    parts = {k:project(rows, take, guide, len(b)) for k, take in groups(rows).items()}
    rings = 3*balance.ALPHA*(b@b.T)
    cov = {k:covariance(p, p, rings) for k, p in parts.items()}
    gains = {k:simple(p, cov[k]) for k, p in parts.items()}
    matched = {}
    for i, j in PAIRS:
        a, c = parts[i], parts[j]
        matched[i+'_over_'+j] = product(a, c, cov[i], covariance(a, c, rings), cov[j])
    return dict(gains=gains, matched=matched)
