"""Two seats per holder. All moving stocks are ordinary lowers."""

from math import cos, pi, sqrt

import numpy as np
from scipy.linalg import block_diag
from scipy.special import betainc

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..native_pairs import cable, visit
from ..work import rule

STEPS = 8192
WAITS = tuple(4**j for j in range(1, 13))
TIMES = (0, 1, 2, *(u+j for u in WAITS for j in (-1, 0, 1)))


def strict():
    """A colour-balanced weak double opens on the actual paid comparison."""
    states = []
    accepted = 0.
    for event in rule.repair(6, 0, 0, 9):
        t = event.term
        p = float(abs(t.amplitude)**2)
        if t.flux**2+event.reserve != 9:
            raise ValueError("Unpaid source")
        if t.right == 5:
            accepted += p
        states.append(dict(collar=t.collar, left=t.left, right=t.right, chance=p,
                           flux=int(t.flux), reserve=event.reserve))
    return dict(records=states, accepted=accepted)


def contact(f, filled):
    """Subtract the full B contact on the filled type, keep the same physical basis."""
    if not filled:
        return cable.target(5, f)
    return cable.target(5, -3-f)-2*RATE*np.eye(2)


def operator(size, f, *, twist=True, gain=RATE):
    """One lower on the occupied guide, with local comparisons active together."""
    if size < 2:
        raise ValueError("Need at least two A receivers")
    h = block_diag(*(contact(f, j % 2) for j in range(2*size-1)))
    for j in range(2*size-2):
        for r in (0, 1):
            t = 2*j+r
            h[t, t+2] = h[t+2, t] = (-1)**(j+r*int(twist))*gain
    return h


def bands(size):
    """The columns are indexed by the open ends of the A receivers."""
    return np.array([[sqrt((1 if j == 0 else 2)/size)*cos((i+.5)*pi*j/size)
                      for j in range(size)] for i in range(size)])


def rise(size, f, steps=STEPS, **settings):
    """Begin with every B contact full. Account for the change at each activation."""
    h0 = operator(size, f, gain=0.)
    h = operator(size, f, **settings)
    b = np.flatnonzero((np.arange(len(h))//2) % 2)
    x = np.eye(len(h), dtype=complex)[:, b]
    work = 0.
    previous = h0
    for s in betainc(9, 5, np.arange(1, steps+1)/steps):
        nxt = h0+s*(h-h0)
        work += np.vdot(x, (nxt-previous) @ x).real
        e, v = np.linalg.eigh(nxt)
        x = v @ (np.exp(-1j*e)[:, None]*(v.conj().T @ x))
        previous = nxt
    p = x @ x.conj().T
    e, v = np.linalg.eigh(h)
    leakage = np.linalg.norm(v[:, len(b):].conj().T @ x)
    initial = np.trace(h0[np.ix_(b, b)])
    if abs(np.trace(h @ p).real-initial-work) > 1e-9 or np.linalg.norm(p @ p-p) > 1e-10:
        raise ValueError("The activation ledger failed")
    return p, dict(steps=steps, leakage=float(leakage), work=float(work),
                   lowest=float(sum(e[:len(b)])-initial))


def offer(size, f, **settings):
    """The source moves its accepted lower into the unoccupied first home."""
    h = operator(size, f, **settings)
    p, logbook = rise(size, f, **settings)
    home = np.eye(len(h))[0]
    full = p @ home
    free = home-full
    accept = float(np.vdot(free, free).real)
    y = free/sqrt(accept)
    paid = float(np.vdot(y, h @ y).real)
    failed = float((1-accept)*h[0, 0]-np.vdot(full, h @ full).real)
    return h, p, y, dict(accept=accept, total=accept*strict()["accepted"],
                          work=paid, weighted_refusal=failed, activation=logbook)


def probe(f):
    """Delay filter effect at a home. Count a click per launch, without renormalizing."""
    u = cable.powers(cable.arm(5, f), 1)
    return np.linalg.matrix_power((np.eye(2)+u.conj().T)/2, visit.ROUNDS)[:, 0]


def rates(size, f, receiver, times, **settings):
    h, p, y, logbook = offer(size, f, **settings)
    v = np.zeros(len(h), complex)
    v[4*receiver:4*receiver+2] = probe(f)
    e, columns = np.linalg.eigh(h)
    a = (v.conj() @ columns)*np.exp(-1j*np.outer(times, e))
    read = a @ columns.conj().T
    occupied = (read.conj()*(read @ p)).sum(axis=1).real
    extra = abs(read @ y)**2
    return occupied, occupied+extra, logbook
