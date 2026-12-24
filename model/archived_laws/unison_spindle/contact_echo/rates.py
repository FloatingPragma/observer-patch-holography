"""Likelihood comparisons for a free turn confined to an observed interval."""

import numpy as np

from ..registration import crossing, fresh
from . import meters, timing

LIMIT = np.log(1/meters.RISK)
SIZE = 4096


def logged(p, bits):
    if not np.isfinite(p).all() or p.min() < -1.e-9 or p.max() > 1+1.e-9:
        raise ArithmeticError('invalid forecast')
    return np.log(np.maximum(1.e-300, np.where(bits, p, 1-p)))


def refine(d, bits, ref, pair, cells, radius):
    """Second bound from the tangent of log and a uniform probability curvature."""
    degree = int(d['age'].max())
    a = d['poly'][:, :degree+1]
    c = d['high'][:, None]
    t = np.arange(degree+1)[:, None]*pair[0]
    u = d['age'][:, None]*pair[1]
    # Sum absolute frequency moments through order two for each amplitude.
    m0, m1, m2 = (abs(a)@abs(t)**k+abs(c)*abs(u)**k for k in range(3))
    curvature = 2*(m1**2+m0*m2)
    target = logged(ref, bits).sum()
    keep = []
    for start in range(0, len(cells), 32):
        indices = np.array(cells[start:start+32])
        r = (2*indices+1)*radius
        powers = np.exp(-1j*t*r)
        high = c*np.exp(-1j*u*r)
        z = a@powers+high
        dz = a@(-1j*t*powers)-1j*u*high
        p = abs(z)**2
        dp = 2*(z.conj()*dz).real
        q = np.where(bits[:, None], p, 1-p)
        slope = np.where(bits[:, None], dp, -dp)
        # A tangent at a larger positive value is valid even at a zero.
        base = np.maximum(1.e-10, q)
        rest = .5*curvature*radius**2
        # Near a zero use an individual upper bound without dividing by q.
        small = q < rest
        individual = np.log(np.maximum(1.e-10, q+abs(slope)*radius+rest))
        tangent = np.log(base)+(q-base+rest)/base
        upper = np.where(small, individual, tangent).sum(axis=0)
        upper += radius*abs(np.where(small, 0., slope/base).sum(axis=0))
        keep.extend(indices[target-upper <= LIMIT+1.e-6].tolist())
    return keep


def cover(d, bits, ref, pair):
    """Cover every multiplier in [0,2] using the registration likelihood bound."""
    n = len(bits)
    freq, coeff = crossing.polynomial(d, np.ones(n, int), bits, ref)
    rates = (freq[:, :2]@pair)[:, None]
    curvature = abs(coeff)@(rates[:, 0]**2)
    radius = 1/SIZE
    allowed = []
    for group in np.array_split(np.arange(SIZE), 32):
        points = ((2*group+1)*radius)[:, None]
        value, slope = crossing.evaluate(rates, coeff, points)
        lower = value-radius*abs(slope[:, 0])-.5*radius**2*curvature
        allowed.extend(group[lower <= LIMIT+1.e-6].tolist())
    # Check the restriction to one frequency against the original probabilities.
    check, _ = crossing.evaluate(rates, coeff, timing.RATES[:, None])
    v = np.where(bits, ref, 1-ref)
    trial = np.array([crossing.observed(d, np.ones(n), bits, (*pair*r, 0.))
                      for r in timing.RATES])
    diff = trial-v
    expected = ((crossing.weight(v)*diff-1/v)*diff).sum(axis=1)
    np.testing.assert_allclose(check, expected, rtol=1.e-9, atol=1.e-6)
    if np.any(check > np.sum(np.log(v)-np.log(np.maximum(trial, 1.e-300)), axis=1)+1.e-6):
        raise ArithmeticError('likelihood check failed')
    allowed = refine(d, bits, ref, pair, allowed, radius)
    groups = []
    for i in allowed:
        if not groups or groups[-1][1] != i:
            groups.append([i, i+1])
        else:
            groups[-1][1] += 1
    return [[2*a/SIZE, 2*b/SIZE] for a, b in groups]


def compare(data, use):
    if not use.any():
        return None
    age = data['age'][use]
    exposure = data['exposure'][use]
    stats = dict(signs=len(age), reset_inside=int((age == exposure).sum()),
                 turns=int(exposure.sum()), moves=int(data['moved'][use].sum()))
    for j, arm in enumerate(fresh.ARMS):
        d = data[arm][use]
        np.testing.assert_array_equal(d['age'], exposure)
        bits = data['bits'][use, j]
        forecast = data['forecast'][use, j]
        obs = data['native'][use, :, j]
        log = logged(obs, bits[:, None]).sum(axis=0)
        ref = logged(forecast, bits).sum()
        stats[arm] = dict(cover=cover(d, bits, forecast, timing.NATIVE[j]),
                          log_against_rates=(ref-log[:-1]).tolist(),
                          log_against_deferred=float(ref-log[-1]),
                          native_over_deferred=float(log[2]-log[-1]),
                          informative_delay=int((abs(obs[:, 2]-obs[:, -1]) > 1.e-8).sum()))
    return stats


def summary(data):
    out = {}
    for j, role in enumerate(('A', 'B')):
        eligible = data['selected'] % 2 == j
        totals = data['span'][:, j]
        out[role] = dict(
            turns=int(totals[:, 0].sum()), covered=int(totals[:, 1].sum()),
            fully_observed=int((totals[:, 0] == totals[:, 1]).sum()),
            reset_at_both=int(totals[:, 2].sum()),
            all=compare(data, eligible),
            electric=compare(data, eligible & data['primary']),
            enclosed=compare(data, eligible & data['complete']))
    return out
