"""Measure three local ranges of labels without choosing an expansion law."""
import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.special import ndtri

from ...unison_loom import balance
from .. import clock
from . import uniformity

WIDTH = 10
WINDOWS = (0, WIDTH, 2*WIDTH)
RISK = .001
Z = -ndtri(RISK/2)


def electric(info, tape, mask, *, spatial=False):
    """Polynomial for the central response test from the received words alone."""
    _, _, f, _, _, _, o, c, z, B = balance.observations(info, tape, mask.astype(int))
    C = B/balance.H
    alpha = balance.ALPHA
    n = 3*WIDTH
    if len(f) <= n:
        raise ValueError('need three windows and one more opening')
    # Both meters see the same value between contacts. Use the zero preparation.
    m = (c[:n]+o[1:n+1])/2
    x = f[:n]-np.diff(m, axis=0, prepend=np.zeros_like(m[:1]))
    y = z[:n]@C.T
    result = []
    sky = []
    if spatial:
        features = uniformity.survey(info)
    for t in WINDOWS:
        h = slice(t, t+WIDTH)
        K = covariance(t)
        smooth = np.linalg.inv(K+np.eye(WIDTH))
        v = smooth@smooth
        a = (x[h]@C)@C.T*(3*alpha)
        w, u = v@K@y[h], v@a
        result.append(moments(x[h], y[h], w, u, C, K))
        if spatial:
            sky.append(uniformity.project(features, w+u/3, y[h]/3-x[h], C, K, 1/3))
    return (result, sky) if spatial else result


def covariance(t):
    step = np.eye(WIDTH)-np.eye(WIDTH, k=-1)
    K = 1.5*(step@step.T)
    if t:
        K[0, 0] += 1.5
    return K


def moments(x, y, v, a, C, K):
    """Contract v+b a with b y-x and evaluate its conditional variance."""
    def dot(u, v):
        return np.sum(u*v)

    def norm(u, v):
        return np.array([dot(u, u), 2*dot(u, v), dot(v, v)])

    p = np.array([-dot(x, v), dot(y, v)-dot(x, a), dot(a, y)])
    q = np.zeros(5)
    L = np.linalg.cholesky(K)
    q[:3] += norm(L.T@v, L.T@a)
    q[2:] += 3*balance.ALPHA*norm(v@C, a@C)
    return np.r_[p, q]


def residual(coef, b):
    variance = poly.polyval(b, coef[3:])
    if np.any(variance <= 0):
        raise ValueError('degenerate electric test')
    return poly.polyval(b, coef[:3])/np.sqrt(variance)


def field_set(coef):
    """Invert the two-sided test on the positive half-line, retaining every island."""
    p = coef[:3]
    f = poly.polysub(poly.polymul(p, p), Z**2*coef[3:])
    roots = poly.polyroots(f)
    if np.any((abs(roots.imag) > 0) & (abs(roots.imag) < 1.e-7)):
        raise ArithmeticError('near-multiple field endpoint')
    real = sorted(float(r.real) for r in roots if r.imag == 0 and r.real > 0)
    if (len(real) == 0 or f[-1] <= 0 or min(np.diff([0., *real])) < 1.e-7
            or any(abs(abs(residual(coef, r))-Z) > 1.e-7 for r in real)):
        raise ArithmeticError('unresolved or unbounded field set')
    cuts = [0., *real]
    return [[max(0., x-1.e-8), y+1.e-8] for x, y in zip(cuts, real)
            if abs(residual(coef, (x+y)/2)) <= Z]


def records(info, tape, signs, *, spatial=False):
    """Withhold answers when determining the hand paths and pulse coefficients."""
    end = min(clock.STOP, len(signs))
    mask = signs != 0
    d = clock.design(info, tape['lo'][:end]-tape['hi'][:end], mask[:end].astype(int))
    d['plus'] = signs[:end][mask[:end]] > 0
    if spatial:
        coeff, sky = electric(info, tape, mask, spatial=True)
        return d, np.asarray(coeff), sky
    return d, np.asarray(electric(info, tape, mask))


def select(d, start):
    """Include a whole run from preparation or reset to read, or none of it."""
    return d[(d['write']-d['age'] >= start) & (d['write'] <= start+WIDTH)]


def probability(d, angle, spindle, width=WIDTH):
    """Log-likelihood inputs and first derivatives in the common low angle."""
    age = d['age'][:, None]
    if np.max(age) > width or np.any(d['poly'][:, width+1:] != 0):
        raise ValueError('hand out of window')
    k = np.arange(width+1) if spindle else np.zeros(width+1)
    end = (clock.RHO if spindle else 1.)*age
    v = np.exp(-1j*np.outer(k, angle))
    high = d['high'][:, None]*np.exp(-1j*end*angle)
    coeff = d['poly'][:, :width+1]
    amp = coeff@v + high
    grad = -1j*(coeff@(k[:, None]*v)+end*high)
    p = abs(amp)**2
    dp = 2*(np.conj(amp)*grad).real
    plus = d['plus'][:, None]
    return np.where(plus, p, 1-p), np.where(plus, dp, -dp)


def hand_set(d, spindle, width=WIDTH):
    """Outer cover on [0,2 pi]. No extra-turn branch is silently identified."""
    if not len(d):
        return [[0., 2*np.pi]]
    p, _ = probability(d, np.array([clock.LOW]), spindle, width)
    if p.min() <= 0:
        raise ArithmeticError('zero reference likelihood')
    floor = np.log(p).sum()+np.log(RISK)-1.e-6
    half_width = np.pi
    nodes = np.array([0])
    radius = d['age'][:, None]*(clock.RHO if spindle else 1.)
    for _ in range(16):
        half_width /= 2
        nodes = (nodes[:, None]*2+np.arange(2)).ravel()
        keep = []
        for start in range(0, len(nodes), 32):
            block = nodes[start:start+32]
            mid = (2*block+1)*half_width
            p, dp = probability(d, mid, spindle, width)
            # Taylor in probability, then one log tangent for the entire cell.
            upper = p+(radius*half_width)**2/4+1.e-11
            limit = np.log(upper).sum(0)+half_width*abs((dp/upper).sum(0))
            keep.extend(block[limit >= floor])
        if not keep:
            raise ArithmeticError('lost the reference angle')
        nodes = np.asarray(keep)
    parts = np.split(nodes, np.flatnonzero(np.diff(nodes) != 1)+1)
    return [[float(2*a[0]*half_width), float(2*(a[-1]+1)*half_width)] for a in parts]
