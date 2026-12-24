"""Conditional sign tests. No signs enter the construction of a forecast."""
from math import lcm

import numpy as np
from scipy.optimize import minimize

from ..unison_loom import arrival_phase as mario
from .clock import LOW, RHO


def turns(d, age, spindle):
    """Distribute a given total time equally among the incoming free turns."""
    a = d['age']
    x = np.broadcast_to(LOW*np.asarray(age)/a if spindle else 0., a.shape)
    y = (RHO if spindle else 1.)*LOW*age
    triplet = np.polynomial.polynomial.polyval(np.exp(-1j*x), d['poly'].T, tensor=False)
    return triplet, d['high']*np.exp(-1j*y)


def nominal(d, spindle):
    t, b = turns(d, d['age'], spindle)
    return abs(t+b)**2


def first_bounds(d, cap, spindle, spread=False, samples=1024):
    """Enclose probability for every admissible first turn. The target itself
    is attainable once the cap reaches LOW, so only the shorter arc matters.
    """
    if np.any(d['age'] != 1) or np.any(d['write'] != 1):
        raise ValueError('need first writes')
    a, b = d['poly'][:, :2].T
    c = d['high']
    cap = np.broadcast_to(cap, a.shape)
    if (cap < 0).any() or not np.isfinite(cap).all():
        raise ValueError('invalid phase limit')
    x, y = (1., RHO) if spindle else (0., 1.)
    if spread:
        # Distance from the zero-turn ray. Unitary operations preserve it.
        angle = np.arccos(np.clip(abs(a+b+c), 0., 1.))
        radius = y*cap/2
        return (np.cos(np.minimum(np.pi/2, angle+radius))**2,
                np.cos(np.maximum(0., angle-radius))**2)
    grid = np.minimum(cap, LOW)[:, None]*np.linspace(0., 1., samples+1)
    prob = abs(a[:, None]+b[:, None]*np.exp(-1j*x*grid)+c[:, None]*np.exp(-1j*y*grid))**2
    # All differences of frequencies lie in [-y,y]. Linear interpolation
    # costs at most sup|p''| times squared grid spacing / 8.
    margin = ((abs(a)+abs(b)+abs(c))*y*grid[:, 1])**2/8
    return (np.where(cap >= LOW, 0., prob.min(1)-margin),
            np.where(cap >= LOW, 1., prob.max(1)+margin))


def log_ratio(p, q, plus):
    if not ((p > 0) & (p < 1) & (q > 0) & (q < 1)).all():
        raise ArithmeticError('singular instrument')
    return np.where(plus, np.log(p/q), np.log((1-p)/(1-q)))


def optical(d, limits, cycle, spindle):
    """The ten comparisons of the Loom budget and two free placement controls."""
    p = nominal(d, spindle)
    out = {}
    for starts in (False, True):
        label = 'offset_' if starts else 'common_'
        for k in (1, 2, 4, 8, 'estimated', 'spread'):
            estimated = k in ('estimated', 'spread')
            if estimated and not starts and k == 'estimated':
                continue
            g = limits['estimated' if estimated else 'declared']
            if g is None:
                out[label+str(k)] = p
                continue
            cap = g*np.log(3)/(2*np.pi)*(cycle if starts else 1)*(1 if estimated else k)
            lo, hi = first_bounds(d, cap, spindle, spread=k == 'spread')
            out[label+str(k)] = np.clip(p, lo-1.e-9, hi+1.e-9)
            if not starts and k == 1:
                out['one_percent'] = np.clip(p, lo-.010000001, hi+.010000001)
    out.setdefault('one_percent', p)
    return out


class TotalTurns:
    """Support function of all mixtures of two total angles in one group.

    At age a the low polynomial sees x/a at each free turn. Its period in
    x divides 2 pi times the least common multiple of the ages. Maximize
    over high phase exactly, then bound the remaining smooth family by a grid.
    """
    def __init__(self, d):
        self.period = lcm(*map(int, np.unique(d['age'])))
        if self.period > 120:
            raise ValueError('outside certified period bound')
        k = self.period
        self.c = np.zeros((len(d), k+1), complex)
        for i, a in enumerate(d['age']):
            self.c[i, ::k//a] = d['poly'][i, :a+1]
        self.b = d['high']
        self.size = (abs(self.c).sum(1)+abs(self.b))**2
        self.freq = np.arange(k+1)
        self.diff = self.freq[:, None]-self.freq

    def support(self, w, q, resolution):
        """Return a maximizing grid point and an upper bound valid off-grid."""
        n = self.period*resolution
        ac = np.zeros(n, complex)
        np.add.at(ac, self.diff, (self.c.T*w)@self.c.conj())
        ac[0] += w@(abs(self.b)**2-q)
        cross = self.c.T@(w*self.b.conj())
        z = np.fft.fft(cross, n)
        values = np.fft.fft(ac).real+2*abs(z)
        j = int(values.argmax())
        y = z[j]/abs(z[j]) if z[j] else 1.
        atom = abs(self.c@np.exp(-2j*np.pi*j/n*self.freq)+self.b*y)**2
        if abs(w@(atom-q)-values[j]) > 1.e-7:
            raise ArithmeticError('inconsistent support')
        # At fixed high angle, all frequency differences in total x are <= 1.
        # Interpolate before taking the supremum over the high angle.
        margin = float(abs(w)@self.size)*(2*np.pi/resolution)**2/8
        return atom, float(values[j]+margin)


def mixed(d, p):
    """Approximate a Bernoulli KL projection, then charge the full support gap.
    The validity of the score does not require optimizer convergence.
    """
    family = TotalTurns(d)
    z = np.exp(-1j*LOW/family.period*family.freq)
    atom = abs(family.c@z+family.b*np.exp(-1j*RHO*LOW))**2
    pool = np.stack([atom, (abs(family.c)**2).sum(1)+abs(family.b)**2])
    mix = np.array([.99, .01])
    for _ in range(24):
        def loss(v):
            q = v@pool
            if (q <= 0).any() or (q >= 1).any():
                return 1.e20, np.zeros_like(v)
            return -float(p@np.log(q)+(1-p)@np.log1p(-q)), pool@((q-p)/(q*(1-q)))
        fit = minimize(loss, mix, jac=True, method='SLSQP', bounds=[(0., 1.)]*len(mix),
                       constraints={'type':'eq', 'fun':lambda v:v.sum()-1,
                                    'jac':lambda v:np.ones_like(v)},
                       options={'ftol':1.e-11,'maxiter':80})
        mix = np.maximum(fit.x, 0.)
        mix /= mix.sum()
        q = np.clip(mix@pool, 1.e-10, 1-1.e-10)
        w = (p-q)/(q*(1-q))
        atom, _ = family.support(w, q, 256)
        if w@(atom-q) < 1.e-5:
            break
        keep = mix > 1.e-9
        pool = np.vstack([pool[keep], atom])
        mix = np.r_[mix[keep]/mix[keep].sum(), 0.]
    _, bound = family.support(w, q, 4096)
    return q, max(bound, 0.)


def central(d, p, spindle):
    """Keep the calibrated transverse sequence. Test all central angle mixtures."""
    t, _ = turns(d, d['age'], spindle)
    b = d['high']
    x = np.empty(len(p), dtype=[('age', float), ('offset', float), ('cross', complex)])
    x['age'] = d['age']*(RHO if spindle else 1.)
    x['offset'] = abs(t)**2+abs(b)**2
    x['cross'] = 2*t.conj()*b
    X, v = mario.design(x)
    q = x['offset']+X@v
    g = X.T@((p-q)/(q*(1-q)))
    return q, float(max(0., np.linalg.norm(g)-g@v))


def arrival(d, tags, spindle):
    """One settlement, moving retained charges only. Columns are wait, sign, crossings."""
    p = nominal(d, spindle)
    t, _ = turns(d, d['age'], spindle)
    alt, high = turns(d, tags[:, 0], spindle)
    result = {'receiver_central':(abs(t+high)**2, 0.),
              'receiver_total':(abs(alt+high)**2, 0.)}
    for split in (False, True):
        _, group = np.unique(tags[:, :3 if split else 2], axis=0, return_inverse=True)
        for kind in ('central', 'total'):
            q, penalty = p.copy(), 0.
            for label in np.unique(group):
                idx = group.ravel()==label
                ages = np.unique(d['age'][idx])
                if len(ages) == 1:
                    continue
                if spindle and kind == 'total':
                    if lcm(*map(int, ages)) > 120:
                        continue
                    choice, cost = mixed(d[idx], p[idx])
                else:
                    choice, cost = central(d[idx], p[idx], spindle)
                # A zero bet is valid if an approximate projection is too loose.
                expected = p[idx]@np.log(p[idx]/choice)+(1-p[idx])@np.log((1-p[idx])/(1-choice))
                if expected > cost:
                    q[idx] = choice
                    penalty += cost
            result[kind+('_split' if split else '')] = q, penalty
    return result
