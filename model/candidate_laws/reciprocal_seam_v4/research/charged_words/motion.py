"""One pitch of the alternative moving law on every physical charge route."""

from math import pi

import numpy as np
from scipy.sparse import csr_matrix, eye, kron
from scipy.sparse.linalg import expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..paired_contacts.release import EVEN, I, ODD, X, Y, Z, exchange, pair
from .clock import edge
from .scale import direction, rates, tilt
from .words import LOW, N, group


def isolated(stock=5, depth=8):
    h = edge(stock)
    held = depth*h.fluxes[0][0]**2/PHASE_DENOMINATOR
    return np.kron(h.hamiltonian, I)+np.kron(I, edge(4).hamiltonian)+held*np.eye(4)


def centre(stock=5):
    return float(np.trace(isolated(stock))/4+RATE*(18+LOW))


def price(pitch, *, stock=5, polar=True, reverse=False):
    """Build the comparison operators before any projection onto a spin or energy."""
    w = group()
    n = eye(N, format="csr")
    axes = w.axes() if polar else [n]*3
    local = np.kron(Y, Z)
    branch = np.kron(I, X)
    paths = [exchange(local, branch, n)]*3
    for theta, axis in zip(pitch, axes, strict=True):
        t = np.cos(theta)*n+1j*np.sin(theta)*csr_matrix(axis)
        paths.append(exchange(local, branch, -t))
    a = w.z @ w.total if reverse else w.total
    route = 12*n+csr_matrix(a)
    h = kron(isolated(stock), n, format="csr")
    return h+RATE*(kron(eye(4), route, format="csr")+6*eye(4*N)-sum(paths))


def align(sign):
    """Read the three analyser axes on the admitted pair and use a common Pauli basis."""
    w = group()
    v = w.inputs(sign)
    a, _, c = w.axes()
    plus = np.linalg.eigh(v.conj().T @ c @ v)[1][:, -1]
    first = v @ plus
    return np.column_stack([first, a @ first])


def packet(sign, s, *, heavy=False):
    """The first half-turn sign fixes a transverse preparation for the second axis."""
    w = group()
    v, kept = w.prepare(sign)
    spin = (v+s*1j*w.left(w.second) @ v)/2
    p = float(np.vdot(spin, spin).real)
    e = direction(tilt(rates(edge().evolve(1))))
    return np.kron(np.kron(e, ODD if heavy else EVEN), spin/np.sqrt(p)), kept[-1]*p


def response(sign, *, polar=True, heavy=False, theta=pi/4):
    """Two spin filters and then the signed local exchange at three matched stops."""
    h = price((0., theta, 0.), polar=polar)
    prepared = [packet(sign, s, heavy=heavy) for s in (-1, 1)]
    v = np.column_stack([x for x, _ in prepared])
    stops = expm_multiply(-1j*h, v, start=0, stop=4, num=5)
    read = kron(np.kron(Y, Z), eye(N), format="csr")
    return np.array([np.linalg.norm(stops[t]+read @ stops[t], axis=0)**2/4
                     for t in (1, 2, 4)])


def slots(sign, heavy=False, stock=5):
    u = edge(stock)
    angle = np.arctan2(1., tilt(rates(u.evolve(1))))/2
    return np.kron(pair(angle, heavy), align(sign))
