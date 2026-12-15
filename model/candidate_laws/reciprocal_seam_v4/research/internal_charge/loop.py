"""Calibrate a phase on booked comparisons. Withhold the spin response."""

from math import cos, log, pi, sin, sqrt

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from .contacts import COORDS, SITES, Release, axes, port, rates, shift
from .read import branches, motion


def settings(tree, x=0, angle=pi/8):
    """Apply opposite signed turns on successive sheets of the y comparison."""
    if x not in (0, 1, 2):
        raise ValueError("Select the first axis of a right-handed cycle")
    tree.move(tree.a, tree.inlets[0])
    charge = tree.cut(0)
    tree.move(tree.inlets[0], tree.a)
    phase = np.zeros((3, SITES))
    phase[(x+1) % 3] = (-charge/3)*angle*(-1.)**COORDS[:, x]
    return phase


def survey(phase, x):
    """Compare two orders of the scalar path bookings before coupling to spin."""
    y = (x+1) % 3
    a, b = [diags(np.exp(1j*phase[j])) @ shift(j) for j in (x, y)]
    loop = (a @ b @ a.getH() @ b.getH()).diagonal()
    return abs(1+loop[:, None]*np.array([1., -1., -1j, 1j]))**2/4


def infer_angle(reports, x):
    p = np.asarray(reports, dtype=float)
    if p.shape != (SITES, 4) or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Use all four comparison settings at every start")
    z = p @ np.array([1, -1, 1j, -1j])
    if np.max(abs(abs(z)-1)) > 1e-10:
        raise ValueError("Lost path coherence")
    a = -.5*np.angle(z)*(-1.)**COORDS[:, x]
    if np.ptp(a) > 1e-10 or np.max(abs(a)) > pi/8 + 1e-10:
        raise ValueError("Use the surveyed alternating exposure")
    return float(a.mean())


def launches(x, full):
    """The local phase pulse has unit modulus. Read both calibrated spin directions."""
    q = np.eye(3)[x]*pi/2
    w = (port(q, full) + 1j*port(-q, full))/sqrt(2)
    return w[:, :2] @ np.linalg.eigh(axes()[(x+2) % 3])[1]


def response(s, x):
    """Propagate the two excesses in the full patch basis. Retain all inlet loads."""
    columns = launches(x, s.dim == 10)
    outputs = expm_multiply(-1j*s.h, columns, start=0, stop=2, num=3)
    return (abs(outputs[1:, SITES*s.dim:])**2).sum(axis=1).T


def predict(fit, angle):
    """No exposed probabilities enter these four intervals."""
    d, g = (sum(fit[k])/2 for k in ("offset", "speed"))
    ed, eg = ((b-a)/2 for a, b in (fit["offset"], fit["speed"]))
    rows = []
    for sign in (-1, 1):
        factor = (2-cos(angle))**2 + (1-sign*sin(angle))**2
        w2 = d*d+g*g*factor
        error = ed+sqrt(factor)*eg + 1e-10
        rows.append([(g*g*factor*sin(t*sqrt(w2))**2/w2, t*error+1e-10)
                     for t in (1, 2)])
    return np.array(rows)


def ratio(observed, speed, angle, allowance):
    """Squared frequency difference in units of speed squared and the loop sine."""
    if abs(sin(angle)) < 1e-8:
        raise ValueError("No resolved loop")
    neg, pos = [branches(pair, allowance)[0] for pair in observed]
    gap = (neg[0]**2-pos[1]**2, neg[1]**2-pos[0]**2)
    all_values = [value/(2*sin(angle)*g*g) for value in gap for g in speed]
    return float(min(all_values)), float(max(all_values))


def compare(tree, x, *, full=True, angle=pi/8):
    base = Release(tree, full=full)
    fit = motion(rates(base))
    phase = settings(tree, x, angle)
    a = infer_angle(survey(phase, x), x)
    forecast = predict(fit, a)
    actual = response(Release(tree, full=full, phase=phase), x)
    return dict(angle=a, forecast=forecast.tolist(), observed=actual.tolist(),
                ratio=ratio(actual, fit["speed"], a, 1e-10))


def sample(observed, speed, angle, trials=2_000_000, seed=311, risk=.01):
    """Sample a single occupied input on a replica. Calibration is held fixed."""
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    error = sqrt(log(8/risk)/(2*trials)) + 1e-10
    hits = np.random.default_rng(seed).binomial(trials, observed)
    return dict(hits=hits.tolist(), trials=trials, seed=seed, risk=risk,
                ratio=ratio(hits/trials, speed, angle, error))
