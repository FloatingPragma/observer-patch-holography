"""Check the roles of the ordered frame, bridge geometry and a separate moving colour."""

from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..native_pairs.frequency import half_angle
from ..port_crossings import occupied, transport
from ..port_motion import ports
from . import bank, reader

SEED = 1489
TRIALS = 2**38
RADIUS = 192*sqrt(log(2*1024/.01)/(2*TRIALS))+1e-6


def companion():
    """Follow one extra two-seat colour across a cut. Keep the odd work and field."""
    z = 1/PHASE_DENOMINATOR
    odd = np.array([[1., -1.], [-1., 1.]])/2
    field = np.array([[0, -1], [3, 2]])**2
    generators = [2*RATE*odd+z*np.diag(f) for f in field]
    rows = []
    for t in (0, 1, 2, 54, 108):
        a, b = [expm(-1j*t*h) for h in generators]
        phase = np.diag(a.conj().T @ b)
        electric = z*(field[1] @ abs(b)**2-field[0] @ abs(a)**2)
        contrast = np.diag(b.conj().T @ odd @ b-a.conj().T @ odd @ a).real
        switch = 2*RATE*contrast
        rows.append(dict(t=t, field=electric.tolist(), switch=switch.tolist(),
                         sum=(electric+switch).tolist(), contrast=abs(phase).tolist(),
                         lag=(-np.angle(phase)).tolist()))
    return rows


def loop(route, pitch):
    """The middle bank on edge j compares the turned j input with its next neighbour."""
    d = np.zeros((96, 96), complex)
    send = np.zeros((192, 24), complex)
    frame = np.eye(24)
    for j, u in enumerate(route):
        row = slice(24*j, 24*j+24)
        send[row] = frame*np.exp(1j*pitch*j)/2
        k = (j+1) % 4
        d[row, row] = u
        d[row, 24*k:24*k+24] = -np.eye(24)
        frame = u @ frame
    if np.linalg.norm(np.exp(4j*pitch)*frame-np.eye(24)) > 1e-10:
        raise ValueError("The launch does not close around the ring")
    return d, send, frame


def circle(m, route, pitch, raw, rng):
    d, send, frame = loop(route, pitch)
    a = np.kron(np.eye(4), m)
    initial = np.column_stack((np.eye(192)[:, 96:], send @ raw))
    rows = []
    for s in reader.TRAIN:
        h = np.block([[a, s*RATE*d.conj().T], [s*RATE*d, -a]])
        e, v = np.linalg.eigh(h)
        w = v.conj().T @ initial
        rates = []
        for t in reader.TIMES:
            out = v[96:] @ (np.exp(-1j*t*e)[:, None]*w)
            rates.append([np.linalg.norm(out[:, :k])**2/96 for k in (96, 120)])
        if np.max(rates) > 1+1e-10 or np.min(rates) < -1e-10:
            raise ValueError("Invalid middle occupation")
        blank, loaded = rng.binomial(TRIALS, np.clip(rates, 0., 1.)).T
        angle = half_angle(96*(blank-loaded)/TRIALS, RADIUS)
        rows.append(dict(angle=angle, lowest=float(e[96]), blank=blank.tolist(),
                         loaded=loaded.tolist()))
    fit = reader.infer(*(row["angle"] for row in rows))
    return dict(pitch=pitch, loop=float(np.trace(frame).real/24), rows=rows,
                price=fit["price"], apparent_gain=fit["gain"])


def run():
    rng = np.random.default_rng(SEED)
    law = occupied.Launch()
    emitted = law.emit(162)[1]
    cases = []
    for side, q in enumerate((-3, 3)):
        h = occupied.guide(side)
        turns = transport.turns(ports.links(q))
        p, r = [turns[j] for j in transport.frames()[0][:2]]
        raw, _ = bank.prepare(h, turns, law.receive(emitted, side)[0])
        for route, pitch in (((p, p, r, r), pi/2), ((p, r, p, r), pi/4)):
            cases.append(dict(side=side, **circle(h[:24, :24], route, pitch, raw, rng)))
    return dict(trials=TRIALS, seed=SEED, radius=RADIUS, cases=cases, companion=companion())
