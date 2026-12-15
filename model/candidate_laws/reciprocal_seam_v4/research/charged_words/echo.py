"""One charged stock against a closed reference, with a spatial turn in one arm."""

from math import asin, ceil, floor, log, pi, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from ..internal_charge.recoil import QUADRATURES
from ..paired_contacts.release import EVEN, ODD
from .clock import edge
from .source import Source
from .words import group

DELAYS = [2**k for k in range(1, 13)]


def price_cycle(s, start=0):
    """Two free exposures at B. Count both changes in link energy during booking."""
    seats = s.seats[1]
    k = group().unit
    i, j = seats[start][k], seats[1-start][k]
    s.move(s.a, i)
    baseline = s.bill
    steps = []
    for a, b in ((i, j), (j, i)):
        before = s.bill
        s.move(a, b)
        steps.append((before, s.bill-before))
    if s.bill != baseline:
        raise ValueError("The reference did not close")
    s.move(i, s.a)
    return np.array(steps)/PHASE_DENOMINATOR


def overlap(v):
    """Exchange the order of two chart half turns on the travelling charge."""
    w = group()
    a, b = w.left(w.first), w.left(w.second)
    x, y = a @ (b @ v), b @ (a @ v)
    return np.vdot(x, y)


def tables(v, *, start=0, shuttle=True, mark=False):
    if abs(np.linalg.norm(v)-1) > 1e-10:
        raise ValueError("Require one normalized address preparation")
    cycle = price_cycle(Source(), start)
    bill = sum(cycle[:, 0]) if shuttle else 2*cycle[0, 0]
    h, u = edge(), edge(4)
    guide = min(cycle[:, 0])
    turn = overlap(v)
    # Interfere all terminal outputs. The two arms undo their input splitters.
    out = []
    for t in DELAYS:
        parked = np.exp(-1j*(t//2)*bill)*np.vdot(ODD, u.evolve(t, ODD))
        free = np.exp(-1j*t*guide)*np.vdot(EVEN, u.evolve(t, EVEN))
        rows = []
        for x in (ODD, np.array([1., 0.])):
            z = parked.conjugate()*free*np.vdot(x, h.evolve(t, x))
            if mark:
                z = 0j
            rows.append([(1+(QUADRATURES.conj()*z*sign).real)/2 for sign in (1., turn)])
        out.append(rows)
    return np.array(out)


def read(p, error):
    if (p.shape != (len(DELAYS), 2, 2, 4) or not 0 < error < .1 or
            not np.all((-error <= p) & (p <= 1+error))):
        raise ValueError("Invalid interference reports")
    if np.max(abs(p[:, :, 0]+p[:, :, 1]-1)) > 2*error:
        raise ValueError("The two spatial orders do not give opposite results")
    if np.max(abs(p[..., ::2]+p[..., 1::2]-1)) > 2*error:
        raise ValueError("The two ports disagree")
    z = p[:, :, 0] @ QUADRATURES
    lo, hi = -pi/2, pi/2
    for t, (x, y) in zip(DELAYS, z, strict=True):
        if t == 2:
            common, split = -np.array([x.imag, y.imag]), np.array([x.real, y.real])
        else:
            common, split = np.array([x.real, y.real]), -np.array([x.imag, y.imag])
        if abs(common[0]-common[1]) > 4*error:
            raise ValueError("The two inputs do not share the same clock phase")
        radius = np.linalg.norm(split)
        bound = 2*sqrt(3)*error
        if abs(split[0]) > 2*error:
            signed = np.sign(split[0])*radius
        else:
            signed = 0.
            bound += radius
        value = complex(signed, common[0]) if t == 2 else complex(common[0], signed)
        if abs(abs(value)-1) > bound or abs(value) <= bound:
            raise ValueError("Unresolved common-arm contrast")
        centre, width = np.angle(value), asin(bound/abs(value))
        first = ceil((t*lo-centre-width)/(2*pi))
        last = floor((t*hi-centre+width)/(2*pi))
        if first != last:
            raise ValueError("Missing or ambiguous signed return")
        phase = centre+2*pi*first
        lo, hi = max(lo, (phase-width)/t), min(hi, (phase+width)/t)
    return float(lo), float(hi)


def sample(trials=2_000_000, seed=557, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    v, kept = group().prepare(1)
    p = tables(v)
    ideal = read(p, 1e-10)
    hits = np.random.default_rng(seed).binomial(trials, np.clip(p, 0, 1))
    error = sqrt(log(2*p.size/risk)/(2*trials))+1e-10
    return dict(delays=DELAYS, risk=risk, seed=seed, trials=trials, ideal=ideal, kept=kept,
                rates=p.tolist(), hits=hits.tolist(), sampled=read(hits/trials, error))
