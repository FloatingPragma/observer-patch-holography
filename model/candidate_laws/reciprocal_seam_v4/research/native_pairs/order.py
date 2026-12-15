"""Use only forward, reversed and stationary bookings. Test finite timing bias."""

from collections import Counter
from itertools import product
from math import acos, cos, log, sin, sqrt

import numpy as np

from . import cable, clocks, frequency, visit

ONE = ((1, 1),)
SIX = ((-1, -1), (1, 1), (1, 1), (1, 1), (1, 0), (1, 1))
SEVEN = ((-1, -1), (1, 1), (-1, 0), (1, 1), (1, 1), (1, 1), (1, 1))


def terms(slots):
    """Trace paths with an even number of changes of the terminal sign."""
    out = Counter()
    for flips in product(*[(0, 1) if v else (0,) for _, v in slots]):
        if sum(flips) % 2:
            continue
        a, b, hand = 0, 1, 1
        for (s, v), flip in zip(slots, flips, strict=True):
            a += s*hand
            if flip:
                hand *= -1
                b *= v*hand
        out[abs(a), sum(flips)] += b
    return {k: v for k, v in out.items() if v}


def trace(series, count, m, p):
    return sum(k*cos(j*m)*sin(p)**r*cos(p)**(count-r) for (j, r), k in series.items())


def certificate(slots):
    l, v = map(sum, zip(*slots))
    n = sum(abs(y) for _, y in slots)
    series = terms(slots)
    coeff = Counter({l: n})
    for (j, r), k in series.items():
        if r == 2:
            coeff[j] -= 2*k
    if sum(coeff.values()) != v*v:
        raise ValueError("Neutral velocity mismatch")
    return dict(ticks=l, length=v, moves=n, curvature=dict(coeff),
                second=3*sum(j*j*k for j, k in coeff.items())-l*l*v*v,
                fourth=5*sum(j**4*k for j, k in coeff.items())-l**4*v*v,
                series=[[j, r, k] for (j, r), k in sorted(series.items())])


def search():
    """Exhaust all sign and shift sequences through length seven by integer moments."""
    out = []
    for n in range(1, 8):
        found = Counter()
        for signs in product((-1, 1), repeat=n):
            l = sum(signs)
            if l <= 0:
                continue
            u = np.cumsum(signs)
            distance = np.tril(u[:, None]-u)
            pairs = distance*(l-distance)
            for shifts in product((-1, 0, 1), repeat=n):
                v = sum(shifts)
                if v <= 0 or (v*l) % 6:
                    continue
                w = np.array(shifts)
                if 12*(w @ pairs @ w) == (v*l)**2:
                    cert = certificate(tuple(zip(signs, shifts)))
                    if cert["second"] != 0:
                        raise ValueError("Trace path and integer moment disagree")
                    found[l, v] += 1
        out.append(dict(length=n, words=6**n,
                        solutions=[[l, v, k] for (l, v), k in sorted(found.items())]))
    return out


def period(f, slots, *, spatial=False, label=5):
    """Use physical placements of the two signs. Reverse by interchanging whole cables."""
    if spatial:
        a, b, move, back = visit.steps(f, label=label)
        flip = np.kron(np.eye(visit.SIZE), np.kron(cable.X, cable.I))
    else:
        a = cable.single(label, f)
        b = np.kron(visit.neutral(1), cable.I)
        move = np.kron(clocks.electric(), cable.I)
        back = np.kron(visit.neutral(3), cable.I)
        flip = np.kron(cable.X, cable.I)
    out = np.eye(len(a))
    for sign, sense in slots:
        gate = a if sign == 1 else flip @ a @ flip
        middle = {1: move, -1: move.conj().T, 0: np.eye(len(a))}[sense]
        out = back @ middle @ b @ gate @ out
    return out


def census(f, slots):
    """Probe the three physical momenta and both orbital branches on the finite ring."""
    cert = certificate(slots)
    _, prep = visit.prepare(f)
    m = prep["energy"]
    l, v = cert["ticks"], cert["length"]
    k = sum(a*cos(j*m) for j, a in cert["curvature"].items())
    response = l*m*k/(sin(l*m)*v*v)
    series = terms(slots)
    neutral = period(f, slots, spatial=True, label=4)
    start = visit.launch(f, label=4)[:, -1]
    arrival = np.linalg.norm((neutral @ start).reshape(3, 4), axis=1)**2
    raw = period(f, slots, spatial=True)
    branches = []
    for p in (0., frequency.PITCH, -frequency.PITCH):
        for price in np.linalg.eigvalsh(cable.target(5, f)):
            a = acos(float(np.clip(trace(series, cert["moves"], price, p), -1., 1.)))
            branches.extend([a, -a])
    actual = np.angle(np.linalg.eigvals(raw))
    return dict(field=f, bias=response-1, neutral=arrival.tolist(),
                error=float(max(abs(np.sort(branches)-np.sort(actual)))),
                low=float(min(abs(actual))), rest=l*m)


def pulse(f, slots, times):
    """Read the occupied sign with and without the prepared extra charge."""
    u = period(f, slots)
    x = visit.prepare(f)[0]
    here = np.r_[x, 0*x]
    start = np.column_stack((np.eye(4)[:, 2:], here))
    rows = []
    for t in times:
        p = abs(here.conj() @ np.linalg.matrix_power(u, t) @ start)**2
        rows.append([sum(p[:2]), sum(p)])
    if max(map(max, rows)) > 1+1e-5:
        raise ValueError("Lost normalization during long hold")
    return np.clip(rows, 0., 1.)


def timed(trials=4_000_000, seed=857, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = 2*len(frequency.TIMES)*len(frequency.FIELDS)
    error = 2*sqrt(log(2*rates/risk)/(2*trials))+1e-5
    times = [4*t for t in frequency.TIMES]
    rows = []
    for f in frequency.FIELDS:
        p = pulse(f, SEVEN, times)
        hits = rng.binomial(trials, p)
        angle = frequency.half_angle((hits[:, 1]-hits[:, 0])/trials, error)
        rows.append(dict(field=f, angle=tuple(x/4 for x in angle), hits=hits.tolist(),
                         rates=p.tolist()))
    return dict(trials=trials, seed=seed, risk=risk, error=error, times=times, rows=rows)


def audit():
    return dict(minimal=search(), probes=timed(),
                schedules=[dict(slots=s, certificate=certificate(s),
                                rows=[census(f, s) for f in frequency.FIELDS])
                           for s in (ONE, SIX, SEVEN)])
