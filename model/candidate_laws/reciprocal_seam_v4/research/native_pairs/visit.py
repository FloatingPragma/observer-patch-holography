"""An ordinary charged release followed by four ordinary neutral releases."""

from math import sqrt

import numpy as np
from scipy.linalg import block_diag

from . import cable

ROUNDS = 72
SIZE = 3


def prepare(f, label=5):
    """Delay the launch relative to storage. Count every first refused flag."""
    x = cable.I[:, 0]
    h, u, _ = cable.block(label, f, 1, 1)
    losses = []
    for _ in range(ROUNDS):
        live = u @ x
        no = (x-live)/2
        losses.append([float(np.vdot(no, no).real), float(np.vdot(no, h @ no).real)])
        x = (x+live)/2
    kept = float(np.vdot(x, x).real)
    x = x/sqrt(kept)
    energy = float(np.vdot(x, h @ x).real)
    reject, work = np.sum(losses, axis=0)
    if abs(reject+kept-1)+abs(work+kept*energy-h[0, 0].real) > 1e-10:
        raise ValueError("A preparation flag is missing")
    return x, dict(kept=kept, losses=losses, energy=energy,
                   spread=float(np.linalg.norm(h @ x-energy*x)))


def neutral(t):
    return cable.powers(cable.arm(4), t)


def pair_rotation(t):
    """Fold a one-occupant sign into a neutral word. On a double use its odd flag."""
    v = neutral(t)
    return block_diag(cable.EVEN @ v @ cable.EVEN, v, cable.ODD @ v @ cable.ODD)


def steps(f, label=5, size=SIZE, hand=1, *, shift=True):
    """First the cable. Then the neutral comparison, routing and its inverse."""
    if size < 3 or hand not in (1, -1):
        raise ValueError("Use at least three holders and one half-turn flag")
    tick = np.kron(np.eye(size), cable.single(label, f))
    forward = np.kron(np.eye(size), np.kron(neutral(1), cable.I))
    backward = np.kron(np.eye(size), np.kron(neutral(3), cable.I))
    move = np.zeros_like(tick)
    for k in range(4*size):
        site, col = divmod(k, 4)
        delta = hand if col < 2 else -hand
        dest = (site+delta) % size if shift else site
        move[4*dest+col, k] = 1
    return tick, forward, move, backward


def advance(f, **settings):
    a, b, c, d = steps(f, **settings)
    return d @ c @ b @ a


def launch(f, label=5, size=SIZE):
    x, _ = prepare(f, label)
    v = np.kron(np.eye(size)[0], np.r_[x, 0*x])
    occupied = np.eye(4*size)[:, [4*i+j for i in range(size) for j in (2, 3)]]
    return np.column_stack((occupied, v))


def flags(f, label=5):
    """Occupied and extra columns. Read the launch holder in both signs at visit two."""
    x, _ = prepare(f, label)
    v = np.linalg.matrix_power(advance(f, label=label), 2) @ launch(f, label)
    incoming = np.kron(cable.I, x.conj()) @ v[:4]
    overlap = abs(incoming)**2
    p = np.stack((overlap[:, :-1].sum(axis=1), overlap.sum(axis=1)))
    if np.min(p) < -1e-10 or np.max(p) > 1+1e-10:
        raise ValueError("Missing or repeated occupation")
    return np.clip(p, 0., 1.)


def pitch(f, p, label=5):
    """Uniform input with a fixed arm phase per directed route."""
    move = np.diag(np.exp(-1j*p*np.array([1., -1.])))
    return np.kron(neutral(3) @ move @ neutral(1), cable.I) @ cable.single(label, f)


def site_rates(f, t, label=5, **settings):
    v = np.linalg.matrix_power(advance(f, label=label, **settings), t) @ launch(f, label)
    extra = v[:, -1]
    return np.sum(abs(extra.reshape(SIZE, 4))**2, axis=1)
