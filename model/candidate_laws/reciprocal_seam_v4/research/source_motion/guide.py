"""Locate an extra stock by subtracting matched empty launches at the same ports."""

from math import sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from ...dynamics import RATE
from ..electric_source import source
from ..native_pairs import cable, visit

SIZE = 4
GAIN = RATE*source.contact.CONVERT[0, source.contact.BASIS.index(5)]


def release(f, size=SIZE, *, hand=1, home=False, even=0., odd=0., gain=GAIN, label=5):
    """Single spatial projection. The second bank uses complementary occupations."""
    if hand not in (1, -1) or size < 2:
        raise ValueError("Use opposite directions on a nontrivial ring")
    m = cable.target(label, f)
    n = 2*size
    a = np.kron(np.eye(size), m)+even*np.eye(n)
    move = np.roll(np.eye(size), hand, axis=0)
    d = gain*np.kron(np.eye(size)-move, np.diag([1., float(not home)]))
    return np.block([[a, d], [d.T, -a.T]])+odd*np.eye(2*n)


def prepare(f, label=5):
    """The paid source makes the first charge. The conjugate stays at the source."""
    if label != 5:
        raise ValueError("This emitter prepares only the lower")
    x = source.evolve(54, 3, source.LINKS, (f, -f), (0, 0))
    p = float(abs(x[source.words().index((5, 0, 0))])**2)
    if abs(abs(x[0])**2+p-1) > 1e-11:
        raise ValueError("Another source word survived")
    orbital, plan = visit.prepare(f)
    total = p*plan["kept"]
    refused = 1-p+p*sum(r[0] for r in plan["losses"])
    if abs(total+refused-1) > 1e-11:
        raise ValueError("A preparation branch is missing")
    return orbital, dict(source=p, held=total, refused=refused, contact=plan)


def beam(mode, orbital, size=SIZE):
    phase = np.exp(2j*np.pi*mode*np.arange(size)/size)/sqrt(size)
    return np.kron(phase, orbital)


def initial(launch):
    """The B complement is full when no conjugates are present."""
    n = len(launch)
    return np.column_stack((np.eye(2*n)[:, n:], np.r_[launch, np.zeros(n)]))


def charge_records(u, start, probes):
    """Read physical A and B occupations, for blank and extra launches."""
    rates = abs(probes.conj().T @ u @ start)**2
    counts = np.stack([rates[:, :-1].sum(axis=1), rates.sum(axis=1)])
    counts[:, counts.shape[1]//2:] = 1-counts[:, counts.shape[1]//2:]
    if counts.min() < -1e-7 or counts.max() > 1+1e-7:
        raise ValueError("Invalid occupation")
    return np.clip(counts, 0., 1.)


def position(f, t, size=SIZE, **settings):
    orbital, _ = prepare(f)
    seats = np.kron(np.eye(size), orbital[:, None])
    u = expm(-1j*t*release(f, size, **settings))
    return charge_records(u, initial(seats[:, 0]), block_diag(seats, seats))


def work(f, t, size=SIZE, **settings):
    """Read terminal work and the signed creation term by matched subtractions."""
    orbital, _ = prepare(f)
    start = initial(np.kron(np.eye(size)[0], orbital))
    h = release(f, size, **settings)
    clean = release(f, size, **{**settings, "gain": 0.})
    moved = expm(-1j*t*h) @ start

    def reading(a):
        return float(np.vdot(moved[:, -1], a @ moved[:, -1]).real)

    return dict(contacts=reading(clean), creation=reading(h-clean),
                input=float(np.vdot(start[:, -1], h @ start[:, -1]).real),
                total=reading(h), receivers=reading(np.eye(len(h))))
