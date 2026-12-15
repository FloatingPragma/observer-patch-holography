"""Interference with a parked charge, work flags and a separate electric impulse."""

from math import acos, asin, atan2, cos, log, pi, sqrt

import numpy as np

from ..charged_tip import meter
from ..opposed_tips import prediction
from . import cable, frequency, visit

WAITS = tuple(8**j for j in range(8))
SPACING = 16


def phase(hits, n, error):
    """Signed cosine and sine, with one certified winding in each interval."""
    lo, hi = -pi/2, pi/2
    for t, (a, b) in zip(WAITS, hits, strict=True):
        x, y = 2*a/n-1, 2*b/n-1
        radius = 2*sqrt(2)*error
        norm = np.hypot(x, y)
        if norm <= radius or abs(norm-1) > radius:
            raise ValueError("Missing or split line")
        direction, half = atan2(y, x), asin(radius/norm)
        if (hi-lo)*t+2*half >= 2*pi:
            raise ValueError("Ambiguous clock winding")
        j = round(((lo+hi)*t/2-direction)/(2*pi))
        lo = max(lo, (direction+2*pi*j-half)/t)
        hi = min(hi, (direction+2*pi*j+half)/t)
        if lo > hi:
            raise ValueError("Clock disagreement")
    return lo, hi


def rest(f, hand=1):
    x, _ = visit.prepare(f)
    _, u, _ = cable.block(5, f, hand, 1)
    # The second sign is full. Withdrawing x leaves the orthogonal column there.
    y = np.array([-x[1].conj(), x[0].conj()])
    rows = []
    for t in WAITS:
        a = np.linalg.matrix_power(u, t)
        z = np.vdot(x, a @ x)
        background = 0. if hand == 1 else abs(np.vdot(x, a @ y))**2/2
        # The store and the tested port carry an equal coherent splitting.
        p = background+abs(z+np.array([1., -1j]))**2/4
        if abs(abs(z)-1) > 1e-7:
            raise ValueError("The launch did not select a sharp price")
        rows.append(np.clip(p, 0., 1.).tolist())
    return rows


def electric():
    """Forward and reverse extra holds, with the unused links still charged."""
    s = [cable.arm(5, f) for f in (-1, -2)]
    base = sum(r.electric[0] for r in s)
    prices = np.array([s[j].electric[1]+s[1-j].electric[0]-base for j in range(2)])
    return np.diag(np.exp(-1j*prices))


def impulse(f):
    """Turn on one whole field hold between the two neutral comparisons."""
    a, b = visit.neutral(1), visit.neutral(3)
    mark = np.kron(b @ electric() @ a, cable.I)
    u = mark @ cable.single(f=f)
    step = np.linalg.matrix_power(u, SPACING)
    x, _ = visit.prepare(f)
    here = np.r_[x, 0*x]
    basis = np.column_stack((np.eye(4)[:, 2:], here))
    rows = []
    for t in frequency.TIMES:
        y = here.conj() @ np.linalg.matrix_power(step, t) @ basis
        p = abs(y)**2
        rows.append([sum(p[:2]), sum(p)])
    if np.max(rows) > 1+1e-5:
        raise ValueError("Lost normalization during long hold")
    return np.clip(rows, 0., 1.)


def work(f, x, gain, field, trials, tail, rng):
    probes = [float(abs(x[0]-x[1])**2/2), float(abs(x[1])**2)]
    k = rng.binomial(trials, probes)
    a, b = [meter.interval(v, trials, tail) for v in k]
    value = [2*gain[j]*a[j]+(1+2*f/3)*field[j]*b[j] for j in (0, 1)]
    return dict(probes=probes, counts=k.tolist(), price=value)


def sample(trials=4_000_000, seed=839, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = 3+2*len(WAITS)+len(frequency.FIELDS)*(2+4*len(WAITS)+2*len(frequency.TIMES))
    eps = sqrt(log(2*rates/risk)/(2*trials))+1e-7
    tail = risk/(2*rates)
    # Neutral release, independent of the impulse and both charged clocks.
    neutral = [float(abs(visit.neutral(t)[1, 0])**2) for t in (1, 63, 1023)]
    gain_hits = rng.binomial(trials, neutral)
    a, b, c = [meter.interval(k, trials, tail) for k in gain_hits]
    gain = [asin(sqrt(k)) for k in a]
    for t, p in ((63, b), (1023, c)):
        gain = meter.refine(gain, 2*t, [1-2*v for v in p])
    colour = prediction.colour()
    dial = np.array([electric()[0, 0]**t for t in WAITS])
    dial_prob = np.column_stack(((1+dial.real)/2, (1-dial.imag)/2))
    hits = rng.binomial(trials, dial_prob)
    k0, k1 = phase(hits, trials, eps)
    rows = []
    for f in frequency.FIELDS:
        x, prep = visit.prepare(f)
        bill = work(f, x, gain, colour["field"], trials, tail, rng)
        clock = [rng.binomial(trials, rest(f, hand)) for hand in (1, -1)]
        m, n = phase(clock[0], trials, eps)
        w, z = phase(clock[1], trials, eps)
        pulse = rng.binomial(trials, impulse(f))
        data = (pulse[:, 1]-pulse[:, 0])/trials
        moving = tuple(x/SPACING for x in frequency.half_angle(data, 2*eps+1e-5))
        discrete = (acos(cos(m)*cos(k0)), acos(cos(n)*cos(k1)))
        continuous = (sqrt(m*m+k0*k0), sqrt(n*n+k1*k1))
        rows.append(dict(field=f, prep=prep, work=bill, addition=(m, n), withdrawal=(-z, -w),
                         clock=[v.tolist() for v in clock], pulse=pulse.tolist(), moving=moving,
                         discrete=discrete, continuous=continuous))
    return dict(trials=trials, seed=seed, risk=risk, rates=rates, error=eps, waits=WAITS,
                gain=gain, gain_hits=gain_hits.tolist(), colour=colour, angle=(k0, k1),
                dial_hits=hits.tolist(), spacing=SPACING, rows=rows)
