"""Local contacts with an occupation-controlled neutral tag and a retained launch bit."""

from functools import lru_cache
from math import sqrt

import numpy as np
from scipy.linalg import block_diag, eigh, expm

from ..turning_scale import frame as f
from ..two_lane import guide

DIVISOR = 512
LEFT = (0, 0, 0)
RIGHT = (1, 2, 3)


def seat(bank, line):
    if line == 2:
        return (f.port(bank)+1j*f.port(bank, 1))/sqrt(2)
    return f.port(bank, line)


@lru_cache(maxsize=1)
def guide_price():
    return block_diag(*(f.block(k)-7*f.G*f.I for k in f.GRID))


def generator(bank, line, address, *, matched=True, spacing=1, divisor=DIVISOR):
    """Use only the physical contact at address, expressed in pitch coordinates."""
    phase = np.exp(-2j*np.pi*(f.GRID @ address)/f.SIDE)/sqrt(f.CELLS)
    v = np.kron(phase, seat(bank, line))
    d = np.eye(f.SEATS+1)[:, -1]
    contact = -np.outer(np.r_[v, 0.], d)
    contact = contact+contact.conj().T
    if not matched:
        contact += np.outer(d, d)+np.outer(np.r_[v, 0.], np.r_[v, 0.].conj())
    h = block_diag(guide_price(), (-1)**bank*spacing*f.G)
    return h, 2*f.G/divisor*contact, np.stack((np.r_[v, 0.], d), axis=1)


@lru_cache(maxsize=12)
def pulse(bank, line, address):
    h, k, ports = generator(bank, line, address)
    energies, modes = eigh(h+k, driver="evd")
    u = (modes*np.exp(-16j*DIVISOR*energies)) @ modes.conj().T
    return u, ports


@lru_cache(maxsize=3)
def wait(t):
    return block_diag(*(expm(-1j*t*(f.block(k)-7*f.G*f.I)) for k in f.GRID))


def transfer(filled, bank, line, destination, delay):
    """Return both local two-port densities and the four recorded outcomes."""
    s = (-1)**bank
    a, left = pulse(bank, line, LEFT)
    b, right = pulse(bank, destination, RIGHT)
    initial = block_diag(filled, 1-bank)
    launch = guide.apply(initial, a)
    pre = wait(delay)
    # Back-propagate just the two terminal comparison columns.
    effect = b.conj().T @ right
    effect[:-1] = pre.conj().T @ effect[:-1]
    initial_r = block_diag(launch[:-1, :-1], bank)
    recovered = effect.conj().T @ initial_r @ effect
    l = s*(1-bank-launch[-1, -1].real)
    r = s*(recovered[1, 1].real-bank)
    corr = np.vdot(effect[:-1, 1], launch[:-1, -1])
    # Opposite store bits are required. The occupation covariance is negative.
    both = l*r+abs(corr)**2
    table = np.array([both, l-both, r-both, 1-l-r+both])
    if table.min() < -1e-10:
        raise ValueError("Inconsistent joint store readings")
    table = np.maximum(0., table)
    before = right.copy()
    before[:-1] = pre.conj().T @ before[:-1]
    stations = ((left.conj().T @ initial @ left, left.conj().T @ launch @ left),
                (before.conj().T @ initial_r @ before, recovered))
    return table/table.sum(), stations


def blank(filled, bank, line, delay):
    """R operates after the same free interval with no contact at L."""
    b, right = pulse(bank, line, RIGHT)
    shot = (b.conj().T @ right)[:-1, 1]
    v = wait(delay+16*DIVISOR).conj().T @ shot
    w = filled if bank == 0 else np.eye(f.SEATS)-filled
    return float(np.vdot(v, w @ v).real)
