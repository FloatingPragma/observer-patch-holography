"""An electric work reading, the same occupied contact in reverse, and a phase reader."""

from itertools import product
from math import acos, asin, atan2, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ...dynamics import RATE, Sector
from . import graph, source

TIMES = (1, 16, 256, 4096)
HELD = ((1, 12), (-2, 12))


def wire(f, hole=False):
    """Orient the physical lower transfer from the initially occupied end."""
    s = Sector([(0, 1)], {0: 5, 1: 0}, [f])
    # A moving hole advances from end 1 to 0 as the lower travels from 0 to 1.
    if hole:
        s = Sector([(1, 0)], {1: 5, 0: 0}, [f])
    if tuple(row[0] for row in s.fluxes) != (f, f+3):
        raise ValueError("The two electric records are inconsistent")
    return s


def exposure(f, t, hole=False, both=False, offset=0.):
    """Switch on the actual charged contact, keeping all addresses on both arms."""
    x, _ = source.prepare()
    full = graph.price()
    reference = full if both else graph.pieces()[1]
    if hole:
        x, full, reference = x.conj(), full.T, reference.T
    full = full+(-offset if hole else offset)*graph.I
    cable = wire(f, hole)
    h = block_diag(reference, full)
    field = np.kron(np.diag(cable.electric), graph.I)
    live = np.kron(cable.hamiltonian, graph.I)
    link = live-field
    initial = np.r_[x, 0*x]
    y = expm(-1j*t*(h+live)) @ initial
    a, b = np.split(y, 2)

    def gain(u):
        return float((np.vdot(y, u @ y)-np.vdot(initial, u @ initial)).real)

    on = float(np.vdot(initial, link @ initial).real)
    off = -float(np.vdot(y, link @ y).real)
    p = float(np.vdot(b, b).real)
    if abs(gain(h)+gain(field)-on-off) > 1e-10:
        raise ValueError("A switch or field price was lost")
    return dict(field=f, count=t, hole=hole, both=both, offset=offset, arrival=p, missed=1-p,
                plus=float(np.linalg.norm(a+b)**2/2), chart=gain(h), electric=gain(field),
                on=on, off=off, work=(on+off-gain(field))/p if p > 1e-12 else None)


def phase_records():
    """Clock of the same lower against the same bridge with the ring contacts parked."""
    x, _ = source.prepare()
    ring, bridge = graph.pieces()
    out = []
    for t in TIMES:
        a = expm(-1j*t*bridge) @ x
        b = expm(-1j*t*(bridge+ring)) @ x
        out.append([float(np.linalg.norm(a+b)**2/4), float(np.linalg.norm(a+1j*b)**2/4)])
    return out


def phase(data, error):
    """Unwrap only a unique intersection of all the measured angles."""
    lo, hi = 0., pi
    for t, (a, b) in zip(TIMES, data, strict=True):
        x, y = 2*a-1, 2*b-1
        radius = sqrt(8)*error
        if radius >= np.hypot(x, y):
            raise ValueError("No direction resolved")
        centre = atan2(y, x)
        width = asin(radius/np.hypot(x, y))
        allowed = []
        for j in range(t//2+2):
            l = max(lo, (centre-width+2*pi*j)/t)
            r = min(hi, (centre+width+2*pi*j)/t)
            if l <= r:
                allowed.append((l, r))
        if len(allowed) != 1:
            raise ValueError("Ambiguous clock or inconsistent readings")
        lo, hi = allowed[0]
    return lo, hi


def controls():
    """Through a neutral contact, then a bare field hold with a lower across one link."""
    edge = Sector([(0, 1)], {0: 4, 1: 0}, [0])
    x = np.exp(-12j*np.asarray(wire(0).electric))
    return [float(abs(edge.evolve(1)[1])**2), float(abs(x.sum()/2)**2)]


def calibrate(data, error):
    p, q = data
    if not error < min(p, q, 1-p, 1-q):
        raise ValueError("Calibration not resolved on this branch")
    g = [asin(sqrt(x)) for x in (p-error, p+error)]
    d = [acos(2*x-1)/12 for x in (q+error, q-error)]
    return g, d


def cost(data, error, rate, field, f):
    p, z = data
    if p <= error:
        raise ValueError("No transfer resolved")
    values = [g*(2*b-1)/a-d*(2*f+3)/3 for g, d, a, b in
              product(rate, field, (p-error, p+error), (z-error, z+error))]
    return min(values), max(values)


def opposite(rows, trials, error, rate):
    """Eliminate the separate field calibration, using both directions of the bias."""
    if [r["field"] for r in rows] != [0, -3] or rows[0]["hole"] != rows[1]["hole"]:
        raise ValueError("Use opposite field costs on the same transfer")
    a, b = [cost(np.asarray(row["hits"])/trials, error, (1.,), (0.,), 0) for row in rows]
    mass = [g*(x+y)/2 for g, x, y in product(rate, a, b)]
    field = [g*(x-y)/2 for g, x, y in product(rate, a, b)]
    return dict(cost=(min(mass), max(mass)), field=(min(field), max(field)))


def predict(rate, field, measured, f, t, number):
    """Independent two-word prediction with an interval for every input."""
    shifts = [number*m+d*(2*f+3)/3 for m, d in product(measured, field)]
    a, b = min(shifts), max(shifts)
    g, h = rate
    small = 0 if a*b <= 0 else min(abs(a), abs(b))/2
    large = max(abs(a), abs(b))/2
    lo, hi = np.hypot(g, small), np.hypot(h, large)
    wave = abs(sin(t*(lo+hi)/2))
    half = t*(hi-lo)/2
    low = max(max(0., wave-half)**2, wave**2-half)
    high = min(1., (wave+half)**2, wave**2+half)
    return g*g/(g*g+large**2)*low, h*h/(h*h+small**2)*high


def sample(trials=2_000_000, seed=743, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    n = 2+2*len(TIMES)+8+3*len(HELD)
    error = sqrt(log(2*n/risk)/(2*trials))+1e-8
    cal = rng.binomial(trials, controls())
    rate, field = calibrate(cal/trials, error)
    rows = []
    for hole in (False, True):
        for f in (0, -3):
            r = exposure(f, 2, hole)
            hits = rng.binomial(trials, [r["arrival"], r["plus"]])
            rows.append(dict(**r, hits=hits.tolist(), cost=cost(hits/trials, error, rate, field, f)))
    opposed = [opposite(pair, trials, error, rate) for pair in (rows[:2], rows[2:])]
    clock = phase_records()
    k = rng.binomial(trials, clock)
    m = phase(k/trials, error)
    predictions = [dict(field=f, t=t, prices=j, interval=predict(rate, field, m, f, t, j))
                   for f, t in HELD for j in (0, 1, 2)]
    return dict(trials=trials, risk=risk, seed=seed, error=error, calibration=cal.tolist(),
                rate=rate, field=field, rows=rows, opposed=opposed, times=TIMES,
                clock=clock, hits=k.tolist(),
                phase=m, predicted=predictions)
