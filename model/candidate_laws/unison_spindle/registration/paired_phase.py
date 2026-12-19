"""Paired phase differences on single reciprocal contacts. All angles are circular."""
from collections import defaultdict
from itertools import product

import numpy as np
from scipy.special import logsumexp

from . import counterflow, fresh, hold_angle

LIMIT = np.log(8000.)
DEPTH = 10
CHANGES = (-.08, .08, -.32, .32, -1., 1., np.pi)


def spectrum(data, bits, ref):
    """Fourier coefficients of each sign probability, with free triplet turns."""
    idle = data['idle'][0]
    if idle not in (0, 1) or not np.all(data['idle'] == idle):
        raise ValueError('mixed incoming waits')
    v = np.where(bits, ref, 1-ref)
    if not np.all((0 < v) & (v <= 1)):
        raise ValueError('invalid forecast')
    amp = data['terms']
    if idle:
        index = np.array([[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0], [0, 0, 1]])
    else:
        if amp[:, 2:4].any():
            raise ValueError('idle term on immediate departure')
        amp = amp[:, [0, 1, 4]]
        index = np.array([[0, 0], [1, 0], [0, 1]])

    # Candidate probability for the observed sign.
    zero = (0,)*index.shape[1]
    terms = defaultdict(complex)
    for k, f in enumerate(index):
        for j, g in enumerate(index):
            terms[tuple(f-g)] += amp[:, k]*amp[:, j].conj()
    keep = sorted(f for f in terms if f >= zero)
    c = np.array([terms[f]*(2 if any(f) else 1) for f in keep])
    c[:, ~bits] *= -1
    c[0, ~bits] += 1
    return np.array(keep), c, float(np.log(v).sum())


def bounds(freq, coeff, log_ref, points, radius):
    """Support -log at the centre probabilities, then bound a single Fourier sum."""
    wave = np.exp(-1j*(points@freq.T))
    prob = wave.real@coeff.real-wave.imag@coeff.imag
    anchor = np.maximum(1.e-5, prob)
    inv = 1/anchor
    value = log_ref-np.log(anchor).sum(axis=1)+(1-prob*inv).sum(axis=1)
    weights = -wave*(inv@coeff.T)
    gradient = weights.imag@freq
    curvature = abs(weights)@(np.abs(freq).sum(axis=1)**2)
    low = value-radius*abs(gradient).sum(axis=1)-.5*radius**2*curvature
    if not np.isfinite(low).all():
        raise ArithmeticError('nonfinite likelihood bound')
    return value, low


def project(freq, coeff, log_ref, centre, depth=DEPTH):
    """Project all boxes that could pass. Never discard an angle on a fit alone."""
    children = np.array(list(product((0, 1), repeat=len(centre))))
    cells = np.zeros((1, len(centre)), dtype=int)
    keep = np.zeros(2**depth, bool)
    for level in range(1, depth+1):
        radius = np.pi/2**level
        cells = (2*cells[:, None]+children).reshape(-1, len(centre))
        inside = np.zeros(2**level, bool)
        active = []
        # Limit the memory for the matrix of sign probabilities.
        batch = min(1024, max(1, 1000000//coeff.shape[1]))
        for start in range(0, len(cells), batch):
            group = cells[start:start+batch]
            group = group[~inside[group[:, -1]]]
            if not len(group):
                continue
            point = centre+(1+2*group)*radius-np.pi
            scores, low = bounds(freq, coeff, log_ref, point, radius)
            active.append(group[low <= LIMIT+1.e-6])
            if level >= 7:
                # A surviving centre can only enlarge the outer set. Include
                # its full projected interval and skip the other boxes there.
                inside[group[scores <= LIMIT, -1]] = True
        cells = np.concatenate(active)
        if level == depth:
            inside[cells[:, -1]] = True
        keep |= np.repeat(inside, 2**(depth-level))
        cells = cells[~inside[cells[:, -1]]]
        if not len(cells):
            break
    return np.flatnonzero(np.diff(np.r_[False, keep, False])).reshape(-1, 2)-2**(depth-1)


def difference(left, right, depth=DEPTH):
    """Closed intervals in integer bin units. Preserve disconnected components."""
    n = 2**depth
    keep = np.zeros(n, bool)
    for (a, b), (c, d) in product(left, right):
        first = (a-d+n//2) % n
        width = min(n, (b-a)+(d-c))
        keep[(first+np.arange(width)) % n] = True
    return np.flatnonzero(np.diff(np.r_[False, keep, False])).reshape(-1, 2)-n//2


def intervals(bins, offset=0., depth=DEPTH):
    return (offset+(2*np.pi/2**depth)*bins).tolist()


def log_score(data, bits, x, z):
    p = np.clip(hold_angle.probability(data, x, 0., x, z), 1.e-12, 1-1.e-12)
    return float(np.where(bits, np.log(p), np.log1p(-p)).sum())


def check(pairs, answers, angles):
    """Fixed predictions. Compare incoming counts to the other hand's reset count."""
    x, y = angles
    data = pairs.ravel()
    bits = answers.ravel()
    z = (1+data['idle'])*y
    incoming = log_score(data, bits, x, z)
    receiver = log_score(data, bits, x, (1+pairs['idle'][:, ::-1].ravel())*y)
    extra = (data['charge'] != 0)*data['idle']
    shifted = [log_score(data, bits, x, z+t*extra)-incoming for t in CHANGES]
    return dict(incoming_gain=incoming-receiver,
                against_fit=float(logsumexp(shifted)-np.log(len(shifted))))


def table(pairs, answers, angles, depth=DEPTH):
    """The eight projections in this table share one risk budget."""
    x, y = angles
    z, total, incoming, receiver, excess = {}, {}, {}, {}, {}
    for side, name in enumerate(('charged', 'unit')):
        hand, other = pairs[:, side], pairs[:, 1-side]
        for i, j in product(range(2), repeat=2):
            use = (hand['idle'] == i) & (other['idle'] == j)
            d = hand[use]
            if len(d):
                centre = np.array([x]*(1+i)+[(1+i)*y])
                ref = np.clip(hold_angle.probability(d, x, y, x, y), 1.e-12, 1-1.e-12)
                poly = spectrum(d, answers[use, side], ref)
                cover = project(*poly, centre, depth)
            else:
                cover = np.array([[-1, 1]])*2**(depth-1)
            z[name, i, j] = cover
            total[f'{name}{i}{j}'] = dict(n=len(d), phase=intervals(cover, (1+i)*y, depth))

    for k in (0, 1):
        diff = {}
        for name in ('charged', 'unit'):
            diff[name] = difference(z[name, 1, k], z[name, 0, k], depth)
            incoming[f'{name}{k}'] = intervals(diff[name], y, depth)
            wait = difference(z[name, k, 1], z[name, k, 0], depth)
            receiver[f'{name}{k}'] = intervals(wait, 0., depth)
        extra = difference(diff['charged'], diff['unit'], depth)
        excess[str(k)] = intervals(extra, 0., depth)
    # Each difference uses both signs at the same appointment. Along the
    # diagonal the two hands have the same age and same receiver wait.
    gap = [difference(z['charged', k, k], z['unit', k, k], depth) for k in (0, 1)]
    equal = difference(gap[1], gap[0], depth)
    return dict(total=total, incoming=incoming, receiver=receiver, excess=excess,
                matched=intervals(equal, 0., depth), fixed=check(pairs, answers, angles))


def compare(pairs, signs, counts, fits, *, subset):
    results = {}
    early, bits, _, calibration = subset
    controls = {}
    for k, arm in enumerate(fresh.ARMS):
        angles = np.angle(np.exp(1j*np.array(fits[arm]['angles'][:2])))
        by_charge = {}
        for name, take in counterflow.groups(pairs):
            by_charge[name] = table(pairs[take], signs[take, :, k], angles)
        results[arm] = by_charge
        fit = calibration[arm]['angles'][:2]
        controls[arm] = dict(angles=fit, **check(early, bits[:, :, k], fit))
    return dict(counts=counts, fit=fits, depth=DEPTH, tables=results, subset=controls)


if __name__ == '__main__':
    counterflow.run(__doc__, compare, subset=True)
