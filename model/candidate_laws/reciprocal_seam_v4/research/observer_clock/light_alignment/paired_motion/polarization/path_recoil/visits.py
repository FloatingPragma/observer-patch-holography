"""Check the two-charge release on unordered seat pairs using paid local visits."""

import numpy as np

from ..paid_path import path


def routing(frame):
    """Eliminate only the input columns in use. The gates act on every seat."""
    v = np.array(frame, dtype=complex, copy=True)
    n, size = v.shape
    commands = []
    for j in range(size):
        for i in range(n-2, j-1, -1):
            x, y = v[i:i+2, j]
            phase = np.angle([x, y])
            theta = np.arctan2(abs(y), abs(x))
            c, s = np.cos(theta), np.sin(theta)
            v[i:i+2] = np.array([[c, s], [-s, c]]) @ (np.exp(-1j*phase[:, None])*v[i:i+2])
            commands.append((i, theta, phase))
    angles = np.zeros(n)
    angles[:size] = np.angle(np.diag(v))
    np.testing.assert_allclose(v, np.eye(n, size)*np.exp(1j*angles[:, None]), atol=1e-10, rtol=0)
    return angles, commands[::-1]


def phases(words, coefficients):
    words *= coefficients[:, None]
    words *= coefficients[None, :]


def apply(words, schedule, *, inverse=False, longer=False):
    """Mirror an unordered pair into both halves of a zero-diagonal table."""
    angles, commands = schedule
    single = path.Line(2, 1)
    occupied = path.Line(2, 2)
    visit = single.visit(0)
    last = np.linalg.matrix_power(visit, 5 if longer else 3)
    if longer:
        last = last @ single.phase([0., np.pi])
    # On a full pair the relative voltage vanishes at every angle.
    full = occupied.rotate(0, 0., longer=longer)[0, 0]
    if not inverse:
        phases(words, np.exp(1j*angles))
    for i, angle, phase in (reversed(commands) if inverse else commands):
        theta = angle-np.pi/2 if longer else angle
        rotation = visit @ single.phase([-theta, theta]) @ last
        gate = np.exp(1j*phase[:, None])*rotation
        both = full*np.exp(1j*phase.sum())
        if inverse:
            gate, both = gate.conj().T, both.conjugate()
        # A third seat is a spectator. A pair on the two active seats
        # follows the 11 block of the contact instrument.
        piece = words[i:i+2]
        value = both*piece[0, i+1]
        piece[:] = gate @ piece
        piece[:, i:i+2] = [[0., value], [value, 0.]]
        words[:, i:i+2] = piece.T
    if inverse:
        phases(words, np.exp(-1j*angles))


def probabilities(words, mask):
    weights = abs(words)**2/2
    if abs(weights.sum()-1.) > 1e-9:
        raise ValueError("A paid sequence lost a charge")
    return np.array([weights[np.ix_(mask, mask)].sum(),
                     2*weights[np.ix_(mask, ~mask)].sum(),
                     weights[np.ix_(~mask, ~mask)].sum()])/weights.sum()


def run(prepared, transform, energy, stops, mask):
    """One encoder, one decoder and different durations on the same forks."""
    n = len(energy)
    wait = {t: np.exp(-1j*t*energy) for t in stops}
    # The decoder is identical for both stops, including on coherent
    # mixtures of the inputs. Its unused columns complete a unitary.
    span = np.column_stack([p[:, None]*prepared for p in wait.values()])
    basis = np.linalg.qr(span)[0]
    load = routing(prepared)
    compress = routing(basis)
    read = routing(transform @ basis)
    initial = np.zeros((n, n), complex)
    initial[0, 1] = initial[1, 0] = 1.
    apply(initial, load)
    observations = {}
    for t, paid in wait.items():
        words = initial.copy()
        phases(words, paid)
        apply(words, compress, inverse=True)
        apply(words, read)
        observations[t] = probabilities(words, mask)
    gates = sum(len(plan[1]) for plan in (load, compress, read))
    maximum = max(cost for _, cost in path.cuts(n, 2))
    return dict(observed=observations, rotations=gates, maximum=maximum, pairs=n*(n-1)//2)
