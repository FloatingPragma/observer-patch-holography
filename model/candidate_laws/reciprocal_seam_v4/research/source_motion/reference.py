"""Prepare a stationary neutral reference before admitting a charge from storage."""

from functools import lru_cache
from math import asin, atan2, ceil, floor, log, pi, sqrt

import numpy as np
from scipy.special import betainc

from . import guide, motion

STEPS = 8192
WAITS = tuple(8**j for j in range(8))


@lru_cache(maxsize=6)
def ramp(f, steps=STEPS):
    """Start with no charged stocks. Turn on the two pair terms together."""
    h0 = guide.release(f, gain=0.)
    h = guide.release(f)
    n = len(h)//2
    x = np.eye(2*n, dtype=complex)[:, n:]
    work = 0.
    previous = h0
    for a in betainc(9, 5, np.arange(1, steps+1)/steps):
        current = h0+a*(h-h0)
        work += np.vdot(x, (current-previous) @ x).real
        e, v = np.linalg.eigh(current)
        x = v @ (np.exp(-1j*e)[:, None]*(v.conj().T @ x))
        previous = current
    if np.linalg.norm(x.conj().T @ x-np.eye(n)) > 1e-10:
        raise ValueError("Invalid occupied reference")
    # Use the spectrum only to audit the prepared reference.
    e, v = np.linalg.eigh(h)
    leakage = np.linalg.norm(v[:, n:].conj().T @ x)
    projection = x @ x.conj().T
    direct = np.trace(h @ projection).real-np.trace(h0[n:, n:]).real
    if abs(work-direct) > 1e-9:
        raise ValueError("An activation change is missing")
    return projection, dict(steps=steps, leakage=float(leakage), work=float(work),
                            minimum=float(e[:n].sum()-np.trace(h0[n:, n:]).real))


def inject(f, offer, *, steps=STEPS):
    """One occupied donor. Keep both charged outcomes of the attempted swap."""
    p, logbook = ramp(f, steps)
    h = guide.release(f)
    y = np.r_[offer, np.zeros(len(offer))]
    if abs(np.linalg.norm(y)-1) > 1e-10:
        raise ValueError("A unit input is required")
    taken = p @ y
    free = y-taken
    yes = float(np.vdot(free, free).real)
    no = float(np.vdot(taken, taken).real)
    if yes < 1e-9 or abs(yes+no-1) > 1e-10:
        raise ValueError("Unresolved charge transfer")
    state = free/sqrt(yes)
    success = np.vdot(state, h @ state).real
    # Blocked branch replaces the occupied projection by the offered mode.
    failed = no*np.vdot(y, h @ y).real-np.vdot(taken, h @ taken).real
    return state, dict(probability=yes, blocked=no, added=float(success),
                       weighted_refusal=float(failed), mean_work=float(yes*success+failed),
                       reference=logbook)


def localized(f):
    x, prep = guide.prepare(f)
    site = np.kron(np.eye(guide.SIZE)[0], x)
    y, report = inject(f, site)
    _, rest = inject(f, guide.beam(0, x))
    probes = np.kron(np.eye(guide.SIZE), x[:, None])
    n = len(site)
    p = abs(probes.conj().T @ y[:n])**2
    q = abs(probes.conj().T @ y[n:])**2
    return dict(field=f, net=(p+q).tolist(), positive=p.tolist(), missing=q.tolist(),
                local=report, uniform=rest, total=prep["held"]*report["probability"])


def measure(f, j):
    """A alone compares a phased port with the stationary one, on successful injections."""
    orbital, _ = guide.prepare(f)
    a, b = [guide.beam(k, orbital) for k in (0, j)]
    y, receipt = inject(f, (a+b)/sqrt(2))
    n = len(a)
    p, _ = ramp(f)
    probes = np.stack([(a+s*b)/sqrt(2) for s in (1, -1, 1j, -1j)])
    probes = np.column_stack((probes, np.zeros_like(probes)))
    e, v = np.linalg.eigh(guide.release(f))
    rates = []
    for t in WAITS:
        z = probes.conj() @ ((v*np.exp(-1j*t*e)) @ v.conj().T)
        r = (z.conj()*(z @ p)).sum(axis=1).real+abs(z @ y)**2
        if r.min() < -1e-9 or r.max() > 1+1e-9:
            raise ValueError("The charged detector failed")
        rates.append(np.clip(r, 0., 1.))
    return np.array(rates), receipt


def difference(k, trials, error):
    """Resolve the single frequency shift without a pair counter or a sign baseline."""
    lo, hi = -pi/2, pi/2
    radius = 2*sqrt(2)*error
    norm = None
    for t, (a, b, c, d) in zip(WAITS, k, strict=True):
        x, y = (a-b)/trials, (d-c)/trials
        r = np.hypot(x, y)
        if r <= radius or (norm is not None and abs(norm-r) > 2*radius):
            raise ValueError("Missing or split charged line")
        if norm is None:
            norm = r
        angle, half = atan2(y, x), asin(radius/r)
        j = ceil((t*lo-angle-half)/(2*pi))
        if j != floor((t*hi-angle+half)/(2*pi)):
            raise ValueError("Ambiguous charged frequency")
        lo = max(lo, (angle+2*pi*j-half)/t)
        hi = min(hi, (angle+2*pi*j+half)/t)
        if lo > hi:
            raise ValueError("Inconsistent charged frequency")
    return lo, hi


def recoil(first, second):
    """Eliminate the common speed from the two kinetic energy differences."""
    a, b = first
    c, d = second
    if a <= 0 or c*c <= 2*b*b or 2*a <= d:
        raise ValueError("No resolved positive inertia")
    lo = (c*c-2*b*b)/(4*b-2*c)
    hi = (d*d-2*a*a)/(4*a-2*d)
    return lo, hi


def sample(trials=8_000_000, seed=1009):
    rates = len(motion.FIELDS)*len(motion.MODES)*len(WAITS)*4
    eps = sqrt(log(2*rates/.01)/(2*trials))+1e-6
    rng = np.random.default_rng(seed)
    rows = []
    for f in motion.FIELDS:
        readings = []
        for j in motion.MODES:
            p, receipt = measure(f, j)
            if receipt["reference"]["leakage"] > 2e-8 or receipt["probability"] < .5:
                raise ValueError("The reference did not settle")
            hits = rng.binomial(trials, p)
            interval = difference(hits, trials, eps)
            readings.append(dict(mode=j, hits=hits.tolist(), receipt=receipt, kinetic=interval))
        rows.append(dict(field=f, readings=readings,
                         rest=recoil(*(r["kinetic"] for r in readings))))
    return dict(seed=seed, trials=trials, rates=rates, error=eps, waits=WAITS, rows=rows)
