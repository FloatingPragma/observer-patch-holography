"""Independent three-receiver replay, with the work of every change and both occupations."""

from math import pi, sqrt

import numpy as np
from scipy.linalg import block_diag, eigh, expm

from ...dynamics import RATE, Sector
from ..charged_tip import four, tip
from ..chart_links import graph
from ..flux_turns import turns
from . import push

SIZE = 3
PITCHES = np.array([0., 2*pi/SIZE, -2*pi/SIZE])
N = len(tip.I)


def end(f):
    link = Sector([(0, 1)], {0: 5, 1: 0}, [f])
    return four.side(False, True)+np.kron(np.diag(link.electric-link.electric[0]), graph.I)


def hands():
    """Find both spins by acting on the slots at each end with a spatial turn."""
    j = graph.generator(turns.axes()[0], left=True)
    return 1j*block_diag(j, j)


def sites(f, plate):
    """Build the real-space generator from individual translations of the three holders."""
    charge = block_diag(*[end(f)]*SIZE)
    right = (tip.I+hands())/2
    left = tip.I-right
    step = np.roll(np.eye(SIZE), 1, axis=0)
    motion = np.kron(step, np.exp(-1j*plate)*right)+np.kron(step.T, np.exp(1j*plate)*left)
    coupling = RATE*(np.eye(SIZE*N)-motion)
    return np.block([[charge, coupling], [coupling.conj().T, -charge]])


def basis(f):
    """Both spin sectors, without selecting a rest mode by its eigenvalue."""
    g = hands()
    signs, v = eigh(g)
    blocks = []
    m = end(f)
    for s in (1, -1):
        x = v[:, s*signs > 0]
        e, r = eigh(x.conj().T @ m @ x)
        blocks.append((e, x @ r))
    energy = np.concatenate([a for a, _ in blocks])
    frame = np.column_stack([u for _, u in blocks])
    hand = np.repeat([1, -1], N//2)
    if np.linalg.norm(g @ frame-frame*hand)+np.linalg.norm(m @ frame-frame*energy) > 1e-10:
        raise ValueError("The spin and energy records disagree")
    return energy, frame, hand


def evolve(m, d, x, t):
    """Exact exponent of each measured two-position block in a constant interval."""
    e = np.sqrt(m*m+abs(d)**2)
    c, a = np.cos(e*t), -1j*np.sin(e*t)/e
    return np.stack(((c+a*m)*x[0]+a*d*x[1], a*d.conj()*x[0]+(c-a*m)*x[1]))


def work(m, d, x):
    return m*(abs(x[0])**2-abs(x[1])**2)+2*(x[0].conj()*d*x[1]).real


def run(f, steps=push.STEPS, duration=push.DURATION):
    """Open the guide from the occupied second seats, then advance the phase plate."""
    m, frame, hand = basis(f)
    k = np.repeat(PITCHES, N)
    h = np.tile(hand, SIZE)
    mass = np.tile(m, SIZE)
    # The first N entries have zero pitch. The extra stock is a uniform input.
    x = tip.cool(f=f)[0]
    extra = np.zeros_like(k, complex)
    extra[:N] = frame.conj().T @ x
    # Each column compares the occupied reference and the added column.
    bank = np.stack((np.zeros_like(extra), np.ones_like(extra)))
    load = np.stack((extra, np.zeros_like(extra)))
    d = 0j*k
    origin = load.copy()
    price = np.zeros(2)
    reports = []
    for open_guide in (True, False):
        count = duration/steps
        for i in range(1, steps+1):
            t = i/steps
            a = t*t*(3-2*t)
            q = a*RATE*(1-np.exp(-1j*k*h)) if open_guide else (
                RATE*(1-np.exp(-1j*(k+a*push.HOLD)*h)))
            for j, v in enumerate((bank, load)):
                price[j] += 2*np.vdot(v[0], (q-d)*v[1]).real
            bank = evolve(mass, q, bank, count)
            load = evolve(mass, q, load, count)
            d = q
        e = np.sqrt(mass**2+abs(d)**2)
        ref = work(mass, d, bank)
        increment = work(mass, d, load)
        initial = work(mass, 0, origin).sum()
        drift = max(abs(ref.sum()+mass.sum()-price[0]), abs(increment.sum()-initial-price[1]))
        if drift > 1e-8:
            raise ValueError("Incomplete accounting of the plate and reference")
        reports.append(dict(stage="open" if open_guide else "push", reference=float(price[0]),
                            loaded=float(sum(price)), difference=float(price[1]),
                            drift=float(drift), pairs=float(np.sum((1+ref/e)/2)),
                            wrong_sign=float((1-np.sum(increment/e))/2)))
    return (origin[:, :N], load[:, :N], bank[:, :N], d[:N], m, frame, reports)


def oscillator(f, plate, t):
    """Independent site preparation, without a pitch or spin reduction."""
    x = tip.cool(f=f)[0]
    v = np.kron(np.ones(SIZE)/sqrt(SIZE), x)
    a = np.r_[v, 0*v]
    return np.vdot(a, expm(-1j*t*sites(f, plate)) @ a)


def direct(f, plate, t):
    m, u, hand = basis(f)
    a = u.conj().T @ tip.cool(f=f)[0]
    z = np.stack((a, 0*a))
    return np.vdot(z, evolve(m, RATE*(1-np.exp(-1j*plate*hand)), z, t))
