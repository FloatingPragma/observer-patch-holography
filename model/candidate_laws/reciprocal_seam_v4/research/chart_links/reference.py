"""An occupied guide, its preparation work and the detector bank subtraction."""

from functools import lru_cache
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import eigh, expm

from ..flux_turns import turns
from . import graph, source, travel


def filling(h, duration, subdivisions):
    """Turn on both rail transfers by the same fraction at all receivers."""
    h0 = travel.release(0.)
    d = h-h0
    q = np.eye(2*graph.N)[:, graph.N:]
    count = duration*subdivisions
    paid = last = positive = 0.
    for j in range(count):
        a = (j+.5)/count
        r = a**3*(10-15*a+6*a*a)
        cost = (r-last)*np.vdot(q, d @ q).real
        positive += max(0., cost)
        paid += cost
        last = r
        e, u = eigh(h0+r*d, driver="evd")
        q = u @ (np.exp(-1j*e/subdivisions)[:, None]*(u.conj().T @ q))
    cost = (1-last)*np.vdot(q, d @ q).real
    paid += cost
    positive += max(0., cost)
    e, u = eigh(h, driver="evd")
    misses = float(np.linalg.norm(u[:, graph.N:].conj().T @ q)**2)
    before = np.trace(h0[graph.N:, graph.N:]).real
    after = np.vdot(q, h @ q).real
    if abs(after-before-paid) > 1e-8:
        raise ValueError("A ramp switch is missing")
    return q, dict(before=float(before), after=float(after), supplied=float(positive),
                   returned=float(positive-paid), misses=misses,
                   excess=float(after-sum(e[:graph.N])))


def impulse(frames, h, direction):
    """Kick every occupied column, hold two counts and reverse the kick."""
    first = after = 0.
    for j, (q, m) in enumerate(zip(frames, h, strict=True)):
        moved = h[(j+direction) % len(h)]
        y = expm(-1j*travel.WAIT*moved) @ q
        first += np.vdot(q, (moved-m) @ q).real
        after += np.vdot(y, (m-moved) @ y).real
    return dict(first=float(first), undo=float(after), net=float(first+after))


@lru_cache(maxsize=2)
def ramp(duration=256, subdivisions=2):
    if duration < 1 or subdivisions not in (1, 2):
        raise ValueError("Choose a positive duration and whole or half counts")
    size = travel.SIZE
    h = [travel.release(2*pi*j/size) for j in range(size)]
    frames, rows = zip(*(filling(m, duration, subdivisions) for m in h))
    if np.linalg.norm(frames[0][:graph.N]) > 1e-10:
        raise ValueError("The zero pattern leaked out of the occupied rail")
    plain = [impulse(frames, h, hand) for hand in (1, -1)]
    x, _ = source.prepare()
    loaded = list(frames)
    loaded[0] = np.column_stack((frames[0], np.r_[x, 0*x]))
    extra = [impulse(loaded, h, hand) for hand in (1, -1)]
    return dict(duration=duration, subdivisions=subdivisions, plain=plain, loaded=extra,
                **{k: sum(row[k] for row in rows) for k in rows[0]})


def detector(q, spin):
    a, b = np.split(q, 2)
    second = b.conj().T @ b
    if spin:
        t = 1j*graph.generator(turns.axes()[2], left=True)
        return second, (second+b.conj().T @ t @ b)/2
    return second, (a+b).conj().T @ (a+b)/2, (a+1j*b).conj().T @ (a+1j*b)/2


def banks(p, times, spin, rng, trials):
    x, _ = source.prepare()
    initial = np.column_stack((np.eye(2*graph.N)[:, graph.N:], np.r_[x, 0*x]))
    e, u = eigh(travel.release(p))
    result = []
    for t in times:
        q = u @ (np.exp(-1j*e*t)[:, None]*(u.conj().T @ initial))
        rows = []
        for f in detector(q, spin):
            counts, means = [], []
            for block in (f[:-1, :-1], f):
                r = np.linalg.eigvalsh(block)
                if min(r) < -1e-10 or max(r) > 1+1e-10:
                    raise ValueError("An occupied column has no count law")
                means.append(float(sum(r)))
                counts.append(int(sum(rng.binomial(trials, np.clip(r, 0., 1.)))))
            rows.append(dict(means=means, counts=counts, difference=(counts[1]-counts[0])/trials))
        result.append(rows)
    return result


def compare(forecast, trials=2_000_000, seed=761, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    n = 3*len(travel.TIMES)+4
    error = sqrt((2*graph.N+1)*log(2*n/risk)/(2*trials))+1e-8
    raw = banks(pi, travel.TIMES, False, rng, trials)
    fit = travel.fit([[r["difference"] for r in row] for row in raw], error)
    held = []
    for hand, target in zip((1, -1), forecast["forecast"], strict=True):
        row, = banks(hand*2*pi/travel.SIZE, (travel.WAIT,), True, rng, trials)
        for key, r in zip(("transfer", "joint"), row, strict=True):
            lo, hi = target[key]
            if not lo-error <= r["difference"] <= hi+error:
                raise ValueError("The loaded bank rejected the impulse prediction")
        held.append(row)
    return dict(trials=trials, risk=risk, seed=seed, error=error,
                raw=raw, fit=fit, held=held)
