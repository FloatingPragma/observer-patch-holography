"""A matched six-site supply for the unit-step transfer, including its refusals."""

from itertools import product
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from ..turning_scale import frame as f
from . import current


def battery():
    a = np.diff(np.eye(6), axis=0)
    j = np.arange(6)
    m = np.cos(pi*(j[:, None]+.5)*j[None, :]/6)/sqrt(3)
    m[:, 0] /= sqrt(2)
    return f.G*a.T @ a, m


def frequencies():
    """List nonzero pair gaps symbolically in units of h and h times sqrt(3)."""
    values = ((0, 0), (2, -1), (1, 0), (2, 0), (3, 0), (2, 1))
    gaps = {(a-c, b-d) for (a, b), (c, d) in product(values, repeat=2)}
    pairs = {(a+c, b+d) for (a, b), (c, d) in product(gaps, repeat=2)}
    return sorted(f.G*(a+b*sqrt(3)) for a, b in pairs if a+b*sqrt(3) > 0)


def moving(bank, line):
    """Follow a missing column on addition and a single occupied column on removal."""
    s = (-1)**bank
    v = f.port(bank, line)
    u = s*(f.B+s*f.AXES[0]) @ v/sqrt(2)
    pair = np.column_stack((v, u))
    h = f.block(current.directed(bank))-7*f.G*f.I
    a = np.zeros((3, 3), complex)
    a[0, 0] = -f.G
    projected = pair.conj().T @ h @ pair
    a[1:, 1:] = -projected.conj() if bank == 0 else projected
    return a


def instrument(bank, line, *, filter_contact=True):
    path, m = battery()
    a = moving(bank, line)
    h = np.kron(a, np.eye(6))+np.kron(np.eye(3), path)
    q = np.kron([1., -1., 0.], m.sum(axis=1)/sqrt(6))
    k = 2*f.G*np.outer(q, q)
    if filter_contact:
        for w in frequencies():
            u = expm((-1j*pi/w)*h)
            k = (k+u @ k @ u.conj().T)/2
    return h, k


def phase(p):
    return np.eye(len(p))+(np.exp(1j*pi/3)-1)*p


def attempt(bank, line, *, adjoint=True, filter_contact=True):
    """Iterate with both phase senses. Price the controls at every change."""
    h, k = instrument(bank, line, filter_contact=filter_contact)
    path, modes = battery()
    d = np.eye(3)[:, 0]
    # The initial column is inherited from the earlier filled input in its ideal limit.
    x = np.kron(np.linalg.eigh(moving(bank, line))[1][:, 0], modes[:, 5])
    target = np.kron(d, modes[:, 4])
    hit = np.kron(np.outer(d, d), np.eye(6))
    ready = np.kron(np.eye(3), np.outer(modes[:, 5], modes[:, 5]))
    forward = reverse = expm(-12j*(h+k))
    out = []
    for depth in range(4):
        y = forward @ x
        amplitudes = y.reshape(3, 6)
        weights = np.linalg.norm(modes.T @ amplitudes.T, axis=1)**2
        paid = (modes[:, 5] @ path @ modes[:, 5]-np.trace(amplitudes.conj() @ path @ amplitudes.T).real)
        residual = np.linalg.norm(y-target*np.vdot(target, y))**2
        # The free expectations telescope across all constant-generator exposures.
        switch = np.vdot(y, h @ y).real-np.vdot(x, h @ x).real
        out.append(dict(level=depth, pulses=3**depth, residue=float(residual),
                        delivered=float(np.vdot(y, hit @ y).real), paid=float(paid),
                        weights=weights.tolist(), switch=float(switch)))
        next_forward = forward @ phase(ready) @ reverse @ phase(hit) @ forward
        inverse = reverse @ phase(hit).conj().T @ forward @ phase(ready).conj().T @ reverse
        forward, reverse = next_forward, inverse if adjoint else next_forward
    return out
