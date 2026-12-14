"""One lower in otherwise empty ports. Resolve the rail beat after a momentum kick."""

from math import asin, atan2, cos, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import block_diag, eigh, expm

from ..charged_words.words import N, group
from . import contact

PITCHES = ((pi, 0., 0.), (pi, pi, 0.))
TIMES = (1, 8, 64, 512)
HOLD = (0., 0., pi/2)
STOP = 4
REPEATS = 64


def cool(seat=0):
    """Repeat an equal comparison of three intervals with idle, keeping sum flags."""
    h = contact.price()
    v = np.eye(N, dtype=complex)[:, seat]
    u = expm(-3j*h)
    initial = float(h[seat, seat].real)
    refusals = []
    for _ in range(REPEATS):
        z = u @ v
        miss = (v-z)/2
        refusals.append([float(np.vdot(miss, miss).real), float(np.vdot(miss, h @ miss).real)])
        v = (v+z)/2
    passed = float(np.vdot(v, v).real)
    v /= sqrt(passed)
    mean = float(np.vdot(v, h @ v).real)
    if np.linalg.norm(np.sum(refusals, axis=0)+[passed, passed*mean]-[1, initial]) > 1e-10:
        raise ValueError("A filter lost work or probability")
    return v, dict(initial=initial, accepted=passed, price=mean, failures=refusals)


def records(p, v, times=TIMES):
    """Record second-rail probability, sum and imaginary comparison on separate copies."""
    h = contact.release(p)
    x = np.r_[v, 0*v]
    e, u = eigh(h)
    out = []
    for t in (2, *times):
        z = u @ (np.exp(-1j*e*t)*(u.conj().T @ x))
        a, b = np.split(z, 2)
        out.append([float(np.vdot(b, b).real), float(np.linalg.norm(a+b)**2/2),
                    float(np.linalg.norm(a+1j*b)**2/2)])
    return np.array(out)


def axis_ratio(load, plus, error):
    if load <= error or plus <= .5+error:
        raise ValueError("The spin-independent rotation is unresolved")
    return ((plus-.5-error)/(load+error), (plus-.5+error)/(load-error))


def energy(data, error):
    """One early sum sets the contrast. Each later clock must fix a unique winding."""
    (load, plus, _), *rows = data
    a, b = axis_ratio(load, plus, error)
    f0, f1 = sqrt(1+a*a), sqrt(1+b*b)
    lo, hi = 0., pi/2
    for t, (p, _, y) in zip(TIMES, rows, strict=True):
        x0, x1 = 1-2*(p+error)*f1**2, 1-2*max(0., p-error)*f0**2
        ends = [(2*(y+d)-1)*f for f in (f0, f1) for d in (-error, error)]
        y0, y1 = min(ends), max(ends)
        length = np.hypot(x1+x0, y1+y0)
        radius = np.hypot(x1-x0, y1-y0)
        if length <= radius:
            raise ValueError("No direction in the timing record")
        angle = atan2(y1+y0, x1+x0)
        width = asin(radius/length)
        allowed = []
        for j in range(t+1):
            l = max(lo, (angle+2*pi*j-width)/(2*t))
            r = min(hi, (angle+2*pi*j+width)/(2*t))
            if l <= r:
                allowed.append((l, r))
        if len(allowed) != 1:
            raise ValueError("Inconsistent or ambiguous quadrature record")
        lo, hi = allowed[0]
    return lo, hi


def fit(first, second):
    a, b = first
    x, y = second
    m2 = ((4*a*a-y*y)/3, (4*b*b-x*x)/3)
    speed2 = ((x*x-b*b)/12, (y*y-a*a)/12)
    if min(*m2, *speed2) <= 0:
        raise ValueError("The two positive coefficients were not resolved")
    rest = tuple(map(sqrt, m2))
    return dict(rest=rest, speed2=speed2, inertia=(rest[0]/speed2[1], rest[1]/speed2[0]))


def predict(fit):
    """Third direction. The initial spin response follows from the port products."""
    l, h = fit["rest"]
    a, b = fit["speed2"]
    lo, hi = sqrt(l*l+2*a), sqrt(h*h+2*b)
    # sin squared is 1-Lipschitz. Bound the total transfer before splitting spin.
    wave = sin(STOP*(lo+hi)/2)**2
    d = STOP*(hi-lo)/2
    r = [2*a*(wave-d)/hi**2, 2*b*(wave+d)/lo**2]
    c = cos(pi/5)
    return dict(transfer=r, forward=[p*(1+c)/2 for p in r], reverse=[p*(1-c)/2 for p in r])


def sample(trials=2_000_000, seed=691, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    v, cooling = cool()
    rng = np.random.default_rng(seed)
    error = sqrt(log(2*34/risk)/(2*trials))+1e-8
    rows, measured = [], []
    for p in PITCHES:
        rates = records(p, v)
        hits = rng.binomial(trials, rates)
        measured.append(energy(hits/trials, error))
        rows.append(dict(pitch=p, rates=rates.tolist(), hits=hits.tolist()))
    model = fit(*measured)
    return dict(trials=trials, risk=risk, seed=seed, cooling=cooling, error=error,
                rows=rows, times=(2, *TIMES), energies=measured, model=model,
                hold=HOLD, count=STOP, prediction=predict(model))
