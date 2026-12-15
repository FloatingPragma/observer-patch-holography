"""One parked seat. Read both interference ports on separate copies at each hold."""

from math import asin, atan2, log, pi, sqrt

import numpy as np

from . import push, sweep

# Covers the probed column's measured preparation and sweep leakage.
ALLOWANCE = 2e-6


def probes(initial, filled, mass, coupling, *, removed=False):
    """The occupied background contributes equally to opposite analyser choices."""
    if abs(np.linalg.norm(initial)-1) > 1e-9:
        raise ValueError("A loaded column is missing")
    if np.max(abs(np.sum(initial.conj()*filled, axis=0))) > 1e-9:
        raise ValueError("The launch overlaps the existing stocks")
    rows = []
    for t in push.WAITS:
        arrival = sweep.evolve(mass, coupling, initial, t)
        reference = sweep.evolve(mass, coupling, filled, t)
        background = np.linalg.norm(np.sum(initial.conj()*reference, axis=0))**2/2
        z = np.vdot(initial, arrival)
        if removed:
            # All other second-rail slots stay filled at zero pitch.
            background = (1-abs(z)**2)/2
        rates = background+abs(z+np.array([1., -1., -1j, 1j]))**2/4
        if min(rates) < -1e-9 or max(rates) > 1+1e-9:
            raise ValueError("Unphysical parked-port rates")
        rows.append(np.clip(rates, 0., 1.).tolist())
    return rows


def line(hits, trials, error):
    """Unwrap signed detector differences without access to the impulse or spectrum."""
    lo, hi = -pi/16, pi/16
    for t, row in zip(push.WAITS, hits, strict=True):
        x, y = np.asarray(row).reshape(2, 2) @ np.array([1., -1.])/trials
        size = np.hypot(x, y)
        radius = 2*sqrt(2)*error+ALLOWANCE
        if size <= radius or abs(size-1) > radius:
            raise ValueError("The clock has no resolved single line")
        angle, half = atan2(y, x), asin(radius/size)
        j = round(((lo+hi)*t/2-angle)/(2*pi))
        # Bound all possible windings before taking the uniquely intersecting one.
        if (hi-lo)*t+2*half >= 2*pi:
            raise ValueError("The clock permits unresolved windings")
        lo = max(lo, (angle+2*pi*j-half)/t)
        hi = min(hi, (angle+2*pi*j+half)/t)
        if lo > hi:
            raise ValueError("Clock disagreement")
    return lo, hi


def readings(f):
    a, b, full, d, m, _, work = sweep.run(f)
    # The two smallest columns come from the selected spin pair at rest.
    e = np.sqrt(m*m+abs(d)**2)
    if m.min() <= 0 or np.sum(m < min(m)+1e-9) != 2:
        raise ValueError("Unresolved minimum")
    outside = float(np.linalg.norm(a[:, m > min(m)+1e-9])**2)
    leakage = max(0., float((1-np.sum(sweep.work(m, d, b)/e))/2))
    if 2*(outside+leakage)+1e-8 > ALLOWANCE:
        raise ValueError("The swept column contains other resolvable lines")
    second = np.stack((np.zeros_like(m), np.ones_like(m)))
    # Remove the second-rail column before putting it coherently back or in the store.
    vacancy = a[::-1]
    empty = second.copy()
    # The hole branch retains the complement of the removed column.
    flags = probes(vacancy, np.zeros_like(second), m, 0*d, removed=True)
    rates = dict(rest=probes(a, empty, m, 0*d), withdrawal=flags,
                 moving=probes(b, full, m, d))
    return dict(field=f, work=work, outside=outside, leakage=leakage, rates=rates)


def sample(trials=2_000_000, seed=811, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = len(push.FIELDS)*3*len(push.WAITS)*4
    error = sqrt(log(2*rates/risk)/(2*trials))+1e-8
    rows = []
    for f in push.FIELDS:
        r = readings(f)
        hits = {k: rng.binomial(trials, v).tolist() for k, v in r["rates"].items()}
        intervals = {k: line(v, trials, error) for k, v in hits.items()}
        a, b = intervals["rest"]
        c, d = intervals["moving"]
        w, z = intervals["withdrawal"]
        # If both signs have a common offset relative to the store, the two
        # signed frequencies are m+offset and -m+offset.
        rows.append(dict(**r, hits=hits, rest=(a, b), moving=(c, d),
                         vacancy=(-z, -w), recoil=(c-b, d-a),
                         offset=((a+w)/2, (b+z)/2)))
    return dict(trials=trials, seed=seed, risk=risk, rates=rates, error=error,
                waits=push.WAITS, rows=rows)
