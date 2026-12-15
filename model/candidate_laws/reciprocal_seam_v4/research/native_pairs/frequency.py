"""Count arrivals on three holders without using a calibrated rest line."""

from math import acos, asin, atan2, cos, log, pi, sqrt, tan

import numpy as np

from . import visit

FIELDS = (0, -1)
PITCH = 2*pi/visit.SIZE
CENTRES = tuple(4**k for k in range(1, 13))
TIMES = (0, 1, 2, *(u+j for u in CENTRES for j in (-1, 0, 1)))
LOCS = (2, 9, 37, 127)


def launches(f):
    """First and second terminal occupation on independent copies of one Fourier port."""
    size = visit.SIZE
    x, prep = visit.prepare(f)
    if prep["spread"] > 1e-9:
        raise ValueError("Unresolved input line")
    phase = np.exp(1j*PITCH*np.arange(size))/sqrt(size)
    read = np.kron(phase, np.r_[x, 0*x])
    v = visit.launch(f)
    v[:, -1] = read
    step = visit.advance(f)
    rates, drift = [], 0.
    for t in TIMES:
        u = np.linalg.matrix_power(step, t)
        drift = max(drift, np.linalg.norm(u.conj().T @ u-np.eye(len(u))))
        a = abs(read.conj() @ u @ v)**2
        rates.append([float(sum(a[:-1])), float(sum(a))])
    if drift > 2e-6:
        raise ValueError("The powered visit exceeds the numerical allowance")
    return np.clip(rates, 0., 1.), float(drift)


def half_angle(data, error):
    """The unknown half-frequency lies in (0, pi/2). Resolve each wrap from the last."""
    if len(data) != len(TIMES):
        raise ValueError("Missing or repeated visits")
    a, b, d = data[:3]
    if min(a-b, a-d) <= 2*error:
        raise ValueError("No resolved motion")
    z0 = (a-d-2*error)/(2*(a-b+2*error))-1
    z1 = (a-d+2*error)/(2*(a-b-2*error))-1
    if not -1 < z0 <= z1 < 1:
        raise ValueError("Unresolved early angle")
    lo, hi = acos(z1)/2, acos(z0)/2
    for t, (a, b, d) in zip(CENTRES, np.reshape(data[3:], (-1, 3)), strict=True):
        x = 2*b-a-d
        y = [(a-d+r)*tan(w) for r in (-2*error, 2*error) for w in (lo, hi)]
        centre = (max(y)+min(y))/2
        radius = np.hypot(4*error, (max(y)-min(y))/2)
        norm = np.hypot(x, centre)
        if norm <= radius:
            raise ValueError("Missing phase direction")
        angle, half = atan2(centre, x), asin(radius/norm)
        if 2*t*(hi-lo)+2*half >= 2*pi:
            raise ValueError("Another winding is possible")
        j = round(((lo+hi)*t-angle)/(2*pi))
        lo = max(lo, (angle+2*pi*j-half)/(2*t))
        hi = min(hi, (angle+2*pi*j+half)/(2*t))
        if lo > hi:
            raise ValueError("No consistent winding")
    return lo, hi


def fit(data, error):
    lo, hi = half_angle(data, error)
    if 2*cos(lo) >= 1:
        raise ValueError("Motion compatible with zero rest price")
    m = (acos(2*cos(lo)), acos(2*cos(hi)))
    return dict(angle=(pi-hi, pi-lo), rest=m, curvature_mass=tuple(map(tan, m)))


def sample(trials=4_000_000, seed=827, risk=.01):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    rates = len(TIMES)*2*len(FIELDS)
    error = 2*sqrt(log(2*rates/risk)/(2*trials))+5e-6
    rows = []
    for f in FIELDS:
        p, drift = launches(f)
        k = rng.binomial(trials, p)
        fit_data = fit((k[:, 1]-k[:, 0])/trials, error)
        rows.append(dict(field=f, rates=p.tolist(), hits=k.tolist(), drift=drift, **fit_data))
    return dict(times=TIMES, trials=trials, risk=risk, seed=seed, rates=rates, error=error, rows=rows)


def predict(current):
    """From the measured rest angle forecast both occupied and loaded local counts."""
    out = []
    for r in current["rows"]:
        a, b = r["rest"]
        m = (a+b)/2
        roll = np.roll(np.eye(3), 1, axis=0)
        turn = np.array([[cos(m), -np.sin(m)], [np.sin(m), cos(m)]])
        zero = np.zeros_like(roll)
        step = np.block([[roll, zero], [zero, roll.T]]) @ np.kron(turn, np.eye(3))
        # In the travelling basis the two signs are circular combinations.
        right = np.eye(3)
        active = np.vstack((right, 1j*right))/sqrt(2)
        idle = np.vstack((1j*right, right))/sqrt(2)
        inputs = np.column_stack((idle, active[:, 0]))
        probes = np.column_stack((active, idle))
        rows = []
        for t in LOCS:
            p = abs(probes.conj().T @ np.linalg.matrix_power(step, t) @ inputs)**2
            rates = np.stack((p[:, :-1].sum(axis=1), p.sum(axis=1)))
            rows.append(dict(t=t, rates=rates.tolist(), error=t*(b-a)/2+1e-7))
        out.append(dict(field=r["field"], rows=rows))
    return out
